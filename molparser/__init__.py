from __future__ import annotations

from . import utils

__version__ = "1.0.0"

__all__ = ["MolParser", "MolParserConfig", "MolParserResult", "UniParserBatchError", "__version__", "utils"]


def __getattr__(name: str):
    if name == "UniParserBatchError":
        from .models.uniparser_api import UniParserBatchError

        return UniParserBatchError
    if name in {"MolParser", "MolParserConfig", "MolParserResult"}:
        from .models import MolParser, MolParserConfig, MolParserResult

        return {"MolParser": MolParser, "MolParserConfig": MolParserConfig, "MolParserResult": MolParserResult}[name]
    raise AttributeError(name)
