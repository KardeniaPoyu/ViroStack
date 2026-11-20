"""Existing extra checks for the owner's registered database receipts."""

from control.config import ConfigError


def validate_receipt(path, files):
    from databases.manage import validate_dvf_models, ResourceError

    try:
        required = validate_dvf_models(path)
    except ResourceError as exc:
        raise ConfigError(str(exc), code="RES003") from exc
    if not required <= set(files):
        raise ConfigError(
            "DVF receipt is missing the selected models or calibration files; register again",
            code="RES003",
        )
