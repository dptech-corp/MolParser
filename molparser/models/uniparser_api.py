"""Recognize molecule crops through Uni-Parser's single-element API."""

import base64
from email.utils import parsedate_to_datetime
import io
import json
import os
import socket
import ssl
import threading
import time
import uuid
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from datetime import datetime, timezone
from http.client import HTTPException
from random import uniform
from urllib.error import HTTPError
from urllib.parse import urlencode
from urllib.request import Request, urlopen

from .io import to_rgb

_HOST = "https://uniparser.dp.tech"
_NETWORK_ERRORS = (OSError, HTTPException, json.JSONDecodeError, UnicodeDecodeError)
_CONNECT_ERRORS = (ssl.SSLCertVerificationError, socket.gaierror, ConnectionRefusedError)


def _ssl_context():
    paths = ssl.get_default_verify_paths()
    if paths.cafile or paths.capath:
        return None
    try:
        import certifi
    except ImportError:
        return None
    return ssl.create_default_context(cafile=certifi.where())


def _base_url():
    return (os.environ.get("UNIPARSER_BASE_URL") or _HOST).rstrip("/")


def _post(key, path, fields, *, form=False, timeout=30):
    body = urlencode(fields) if form else json.dumps(fields)
    request = Request(_base_url() + path, data=body.encode(), headers={
        "X-API-Key": key,
        "Content-Type": "application/x-www-form-urlencoded" if form else "application/json",
    })
    try:
        with urlopen(request, timeout=timeout, context=_ssl_context()) as response:
            reply = json.load(response)
    except HTTPError as exc:
        with exc:
            try:
                payload = json.loads(exc.read(4096))
            except (ValueError, OSError, HTTPException):
                payload = {}
        if isinstance(payload, dict):
            detail = payload.get("description") or payload.get("detail")
            if isinstance(detail, (list, dict)):
                detail = json.dumps(detail, ensure_ascii=False)
            if isinstance(detail, str) and detail:
                exc.msg = detail.replace(key, "[redacted]")[:512]
        raise
    if not isinstance(reply, dict):
        raise HTTPException("Uni-Parser response must be a JSON object")
    if isinstance(reply.get("description"), str):
        reply["description"] = reply["description"].replace(key, "[redacted]")
    return reply


def _parse_retry_after(raw):
    value = str(raw).strip()
    if not value:
        return None
    try:
        return max(0.0, float(value))
    except ValueError:
        pass
    try:
        dt = parsedate_to_datetime(value)
    except (TypeError, ValueError):
        return None
    if dt.tzinfo is None:
        dt = dt.replace(tzinfo=timezone.utc)
    return max(0.0, (dt - datetime.now(timezone.utc)).total_seconds())


def _sleep(delay, *, deadline=None, cancel=None):
    if deadline is not None:
        remaining = deadline - time.monotonic()
        if remaining <= 0:
            raise TimeoutError("Timed out waiting for molecule recognition")
        delay = min(delay, remaining)
    if cancel is not None:
        if cancel.wait(delay):
            raise RuntimeError("Uni-Parser recognition cancelled")
    else:
        time.sleep(delay)


def _backoff(attempt, error=None, *, deadline=None, cancel=None):
    delay = min(2 ** attempt, 8) + uniform(0, 0.5)
    if isinstance(error, HTTPError):
        retry_after = _parse_retry_after((error.headers or {}).get("Retry-After", ""))
        if retry_after is not None:
            if retry_after > 60:
                raise RuntimeError(f"Server requested retry after {retry_after:g}s") from error
            delay = max(delay, retry_after)
    _sleep(delay, deadline=deadline, cancel=cancel)


def _is_not_found(exc):
    return isinstance(exc, HTTPError) and exc.code == 400 and "not found" in str(exc.msg).lower()


def _recognize_crop(image, key, token, cancel=None):
    buf = io.BytesIO()
    to_rgb(image).save(buf, format="PNG")
    fields = dict(img=base64.b64encode(buf.getvalue()).decode("ascii"), token=token,
                  type="molecule", quality="standard", children_mode="none", sync="false")
    submit_error = None
    for attempt in range(4):
        if cancel is not None and cancel.is_set():
            raise RuntimeError("Uni-Parser recognition cancelled")
        try:
            reply = _post(key, "/trigger-item-async", fields, form=True)
            if reply.get("status") == "error":
                raise RuntimeError(reply.get("description", "Submission failed"))
            break
        except HTTPError as exc:
            if exc.code == 429 and attempt < 3:
                _backoff(attempt, exc, cancel=cancel)
                continue
            if exc.code not in (500, 502, 503, 504):
                raise
            submit_error = exc
            break
        except _NETWORK_ERRORS as exc:
            if isinstance(getattr(exc, "reason", exc), _CONNECT_ERRORS):
                raise
            submit_error = exc
            break

    query = dict(token=token, content=False, pages_dict=True, molecule_source=False)
    deadline = time.monotonic() + 300
    failures = 0
    delay = 0.5
    while True:
        if cancel is not None and cancel.is_set():
            raise RuntimeError("Uni-Parser recognition cancelled")
        remaining = deadline - time.monotonic()
        if remaining <= 0:
            break
        try:
            reply = _post(key, "/get-result", query, timeout=min(30, max(1.0, remaining)))
        except _NETWORK_ERRORS as exc:
            if isinstance(getattr(exc, "reason", exc), _CONNECT_ERRORS):
                raise
            if isinstance(exc, HTTPError) and exc.code not in (429, 500, 502, 503, 504):
                if not _is_not_found(exc):
                    raise
                if submit_error is None:
                    if failures >= 1:
                        raise
                elif failures >= 3:
                    raise RuntimeError(f"Submission outcome unknown ({submit_error}); {exc}") from exc
            if failures >= 3:
                raise
            _backoff(failures, exc, deadline=deadline, cancel=cancel)
            failures += 1
            continue
        failures = 0
        status = reply.get("status")
        if status == "success":
            pages = reply.get("pages_dict")
            if not isinstance(pages, list) or not all(isinstance(page, list) for page in pages):
                raise ValueError("Uni-Parser result has invalid pages_dict")
            captions = [item.get("caption") for page in pages
                        for item in page if isinstance(item, dict) and item.get("type") == "molecule"]
            if len(captions) != 1 or not isinstance(captions[0], str) or not captions[0].strip():
                raise ValueError("Expected one molecule with a non-empty caption")
            return captions[0]
        if status not in ("undefined", "waiting", "processing"):
            raise RuntimeError(reply.get("description") or f"Unexpected task status {status!r}")
        _sleep(delay, deadline=deadline, cancel=cancel)
        delay = min(5, delay * 1.5)
    raise TimeoutError("Timed out waiting for molecule recognition")


class UniParserBatchError(RuntimeError):
    """A crop batch failed. parse() attaches successful MolParserResult objects."""

    def __init__(self, captions, tokens, errors):
        index = next(iter(errors))
        extra = f" (+{len(errors) - 1} more)" if len(errors) > 1 else ""
        super().__init__(f"Uni-Parser crop {index}, token {tokens[index]}{extra}: {errors[index]}")
        self.captions = captions
        self.tokens = tokens
        self.errors = errors
        self.partial_results = []
        self.crop_locations = {}


def recognize(images, key, workers):
    captions = [""] * len(images)
    tokens = {}
    errors = {}
    cancel = threading.Event()
    remaining = iter(enumerate(images))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        pending = {}

        def submit_next():
            entry = next(remaining, None)
            if entry is not None:
                index, image = entry
                token = uuid.uuid4().hex
                tokens[index] = token
                pending[pool.submit(_recognize_crop, image, key, token, cancel)] = index

        for _ in range(min(workers, len(images))):
            submit_next()
        try:
            while pending:
                done, _ = wait(pending, return_when=FIRST_COMPLETED)
                for future in done:
                    index = pending.pop(future)
                    try:
                        captions[index] = future.result()
                    except Exception as exc:
                        errors[index] = exc
                        if isinstance(exc, HTTPError) and exc.code in (401, 403):
                            cancel.set()
                        elif isinstance(getattr(exc, "reason", exc), _CONNECT_ERRORS):
                            cancel.set()
                if not errors:
                    for _ in done:
                        submit_next()
        except BaseException:
            cancel.set()
            raise
    if errors:
        raise UniParserBatchError(captions, tokens, errors) from next(iter(errors.values()))
    return captions
