import json
import logging
import os
from typing import Any, Optional, Union

import requests
from requests.exceptions import (
    ConnectionError,
    HTTPError,
    Timeout,
)
from tenacity import (
    after_log,
    before_sleep_log,
    retry,
    retry_if_exception,
    retry_if_exception_type,
    stop_after_attempt,
    stop_after_delay,
    wait_exponential,
)

from atomict.exceptions import APIValidationError, PermissionDenied
from atomict.utils.tenacity import before_log

logger = logging.getLogger(__name__)


def is_http_5xx_error(exception):
    """These are the HTTP errors that we should attempt to retry on."""
    return (
        isinstance(exception, HTTPError)
        and exception.response is not None
        and 500 <= exception.response.status_code < 600
    )


@retry(
    stop=(stop_after_attempt(5) | stop_after_delay(300)),
    wait=wait_exponential(multiplier=2, min=1, max=30),
    retry=(retry_if_exception_type((ConnectionError, Timeout)) | retry_if_exception(is_http_5xx_error)),
    before=before_log(logger, logging.INFO),
    after=after_log(logger, logging.INFO),
    before_sleep=before_sleep_log(logger, logging.WARNING),
)
def get(path: str, api_root: Optional[str] = None, token: Optional[str] = None) -> Any:
    api_root = api_root or os.environ.get("AT_SERVER", "https://api.atomictessellator.com")
    token = token or os.environ.get("AT_TOKEN")
    headers = {"Accept": "application/json", "Content-Type": "application/json"}

    if token:
        headers["Authorization"] = f"Token {token}"

    response = requests.get(f"{api_root}/{path}", headers=headers, timeout=120)

    content_type = response.headers.get("Content-Type")

    if response.status_code == requests.codes.ok and content_type == "application/json":
        resp = response.json()

        # This is truely hideous, an error can take many forms, not just permission denied
        # This really needs to be cleaned up
        # This hack about the paths is because the task object is special case where it has a legitimate
        # field called "error" -
        # We need to standardize a response type from the server, likely the django rest framework response
        if "error" in resp and resp["error"] is not None and "api/tasks/" not in path:
            raise PermissionDenied(resp["error"])
        else:
            return resp
    elif (
        response.status_code == requests.codes.ok and content_type != "application/json"
    ):
        return response.content
    elif response.status_code == requests.codes.bad_request:
        raise APIValidationError(response.json())
    elif response.status_code == requests.codes.forbidden:
        raise PermissionDenied(response.json())
    else:
        response.raise_for_status()


@retry(
    stop=(stop_after_attempt(5) | stop_after_delay(300)),
    wait=wait_exponential(multiplier=2, min=1, max=30),
    retry=(retry_if_exception_type((ConnectionError, Timeout)) | retry_if_exception(is_http_5xx_error)),
    before=before_log(logger, logging.INFO),
    after=after_log(logger, logging.INFO),
    before_sleep=before_sleep_log(logger, logging.WARNING),
)
def post(path: str, payload: dict, files=None, extra_headers=None, api_root: Optional[str] = None, token: Optional[str] = None) -> Any:  # noqa: PLR0912, PLR0913
    # Jesus christ this logic needs cleaning up
    extra_headers = extra_headers or {}
    if not files and "Content-Type" not in extra_headers:
        headers = {"Content-Type": "application/x-www-form-urlencoded"}
    else:
        headers = {}

    data: Union[dict, str] = payload
    if extra_headers:
        if "Content-Type" in extra_headers:
            headers["Content-Type"] = extra_headers["Content-Type"]
            data = json.dumps(payload)
        else:
            headers.update(extra_headers)

    api_root = api_root or os.environ.get("AT_SERVER", "https://api.atomictessellator.com")
    token = token or os.environ.get("AT_TOKEN")

    if token:
        headers["Authorization"] = f"Token {token}"

    if files is not None:
        response = requests.post(
            f"{api_root}/{path}", data=data, headers=headers, files=files, timeout=120
        )
    else:
        response = requests.post(f"{api_root}/{path}", data=data, headers=headers, timeout=120)

    if response.status_code in [requests.codes.ok, requests.codes.created]:
        resp = response.json()

        if "error" in resp and "api/tasks/" not in path:
            raise PermissionDenied(resp["error"])
        else:
            return resp

    elif response.status_code == requests.codes.bad_request:
        raise APIValidationError(response.json())
    elif response.status_code == requests.codes.forbidden:
        raise PermissionDenied(response.json())
    else:
        response.raise_for_status()


@retry(
    stop=(stop_after_attempt(5) | stop_after_delay(300)),
    wait=wait_exponential(multiplier=2, min=1, max=30),
    retry=(retry_if_exception_type((ConnectionError, Timeout)) | retry_if_exception(is_http_5xx_error)),
    before=before_log(logger, logging.INFO),
    after=after_log(logger, logging.INFO),
    before_sleep=before_sleep_log(logger, logging.WARNING),
)
def patch(path: str, payload: dict, api_root: Optional[str] = None, token: Optional[str] = None) -> Any:
    payload_enc = json.dumps(payload)
    headers = {"Content-Type": "application/json"}

    api_root = api_root or os.environ.get("AT_SERVER", "https://api.atomictessellator.com")
    token = token or os.environ.get("AT_TOKEN")

    if token:
        headers["Authorization"] = f"Token {token}"
    response = requests.patch(f"{api_root}/{path}", data=payload_enc, headers=headers, timeout=120)

    if response.status_code == requests.codes.ok:
        resp = response.json()

        if resp.get("error") is not None and "api/tasks/" not in path:
            raise Exception(resp["error"])
        else:
            return resp

    elif response.status_code == requests.codes.bad_request:
        raise APIValidationError(response.json())
    elif response.status_code == requests.codes.forbidden:
        raise PermissionDenied(response.json())
    else:
        response.raise_for_status()


@retry(
    stop=(stop_after_attempt(5) | stop_after_delay(300)),
    wait=wait_exponential(multiplier=2, min=1, max=30),
    retry=(retry_if_exception_type((ConnectionError, Timeout)) | retry_if_exception(is_http_5xx_error)),
    before=before_log(logger, logging.INFO),
    after=after_log(logger, logging.INFO),
    before_sleep=before_sleep_log(logger, logging.WARNING),
)
def delete(path: str, api_root: Optional[str] = None, token: Optional[str] = None) -> Any:
    headers = {}

    api_root = api_root or os.environ.get("AT_SERVER", "https://api.atomictessellator.com")
    token = token or os.environ.get("AT_TOKEN")

    if token:
        headers["Authorization"] = f"Token {token}"
    response = requests.delete(f"{api_root}/{path}", headers=headers, timeout=120)

    if response.status_code == requests.codes.ok:
        resp = response.json()

        if resp.get("error") is not None and "api/tasks/" not in path:
            raise Exception(resp["error"])
        else:
            return resp

    elif response.status_code == requests.codes.bad_request:
        raise APIValidationError(response.json())
    elif response.status_code == requests.codes.forbidden:
        raise PermissionDenied(response.json())
    else:
        response.raise_for_status()
