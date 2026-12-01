"""Recognize molecule crops through Uni-Parser's single-element API."""

import base64
import io
import json
import time
import uuid
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from http.client import IncompleteRead, RemoteDisconnected
from random import uniform
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import Request, urlopen

_HOST = "https://uniparser.dp.tech"
_NETWORK_ERRORS = (URLError, TimeoutError, IncompleteRead, RemoteDisconnected)


def _post(key, path, fields, *, form=False):
    body = urlencode(fields) if form else json.dumps(fields)
    request = Request(_HOST + path, data=body.encode(), headers={
        "X-API-Key": key,
        "Content-Type": "application/x-www-form-urlencoded" if form else "application/json",
    })
    with urlopen(request, timeout=30) as response:
        return json.load(response)


def _backoff(attempt, error=None):
    delay = min(2 ** attempt, 8) + uniform(0, 0.5)
    if isinstance(error, HTTPError):
        retry_after = error.headers.get("Retry-After", "")
        if retry_after.isdigit():
            if int(retry_after) > 60:
                raise RuntimeError(f"Server requested retry after {retry_after}s") from error
            delay = max(delay, int(retry_after))
    time.sleep(delay)


def _recognize_crop(image, key, token):
    buf = io.BytesIO()
    image.save(buf, format="PNG")
    fields = dict(img=base64.b64encode(buf.getvalue()).decode("ascii"), token=token,
                  type="molecule", quality="standard", children_mode="none", sync="false")
    for attempt in range(4):
        try:
            reply = _post(key, "/trigger-item-async", fields, form=True)
            if reply.get("status") == "error":
                raise RuntimeError(reply.get("description", "Submission failed"))
            break
        except HTTPError as exc:
            if exc.code == 429 and attempt < 3:
                _backoff(attempt, exc)
                continue
            if exc.code not in (500, 502, 503, 504):
                raise
            break  # Submission outcome unknown. Query the original token.
        except _NETWORK_ERRORS:
            break

    query = dict(token=token, content=False, pages_dict=True, molecule_source=False)
    deadline = time.monotonic() + 300
    failures = 0
    delay = 0.5
    while time.monotonic() < deadline:
        try:
            reply = _post(key, "/get-result", query)
        except _NETWORK_ERRORS as exc:
            if isinstance(exc, HTTPError) and exc.code not in (429, 500, 502, 503, 504):
                raise
            if failures >= 3:
                raise
            _backoff(failures, exc)
            failures += 1
            continue
        failures = 0
        status = reply.get("status")
        if status == "success":
            captions = [item.get("caption") for page in reply["pages_dict"]
                        for item in page if item.get("type") == "molecule"]
            if len(captions) != 1 or not isinstance(captions[0], str) or not captions[0].strip():
                raise ValueError("Expected one molecule with a non-empty caption")
            return captions[0]
        if status not in ("undefined", "waiting", "processing"):
            raise RuntimeError(reply.get("description") or f"Unexpected task status {status!r}")
        time.sleep(delay)
        delay = min(5, delay * 1.5)
    raise TimeoutError("Timed out waiting for molecule recognition")


def recognize(images, key, workers):
    captions = [""] * len(images)
    remaining = iter(enumerate(images))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        pending = {}

        def submit_next():
            entry = next(remaining, None)
            if entry is not None:
                index, image = entry
                token = uuid.uuid4().hex
                pending[pool.submit(_recognize_crop, image, key, token)] = (index, token)

        for _ in range(min(workers, len(images))):
            submit_next()
        while pending:
            done, _ = wait(pending, return_when=FIRST_COMPLETED)
            for future in done:
                index, token = pending.pop(future)
                try:
                    captions[index] = future.result()
                except Exception as exc:
                    raise RuntimeError(f"Uni-Parser crop {index}, token {token}: {exc}") from exc
            for _ in done:
                submit_next()
    return captions
