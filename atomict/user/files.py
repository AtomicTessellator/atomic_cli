import logging
import os
from typing import Any, Optional

import requests
from requests.exceptions import ConnectionError, HTTPError, Timeout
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

from atomict.api import get, is_http_5xx_error, post
from atomict.utils.tenacity import before_log

logger = logging.getLogger(__name__)

# Files larger than this go straight to storage, bypassing the 100 MB request limit.
try:
    DIRECT_UPLOAD_THRESHOLD = int(os.getenv("DIRECT_UPLOAD_THRESHOLD", 64 * 1024**2))
except ValueError:
    raise ValueError("DIRECT_UPLOAD_THRESHOLD must be an integer")

_JSON = {"Content-Type": "application/json"}


@retry(
    stop=(stop_after_attempt(5) | stop_after_delay(300)),
    wait=wait_exponential(multiplier=2, min=1, max=30),
    retry=(retry_if_exception_type((ConnectionError, Timeout)) | retry_if_exception(is_http_5xx_error)),
    before=before_log(logger, logging.INFO),
    after=after_log(logger, logging.INFO),
    before_sleep=before_sleep_log(logger, logging.WARNING),
)
def _put_file(url: str, full_path: str) -> None:
    # Fresh handle per attempt so a retry re-sends the whole file. No auth
    # header: the URL is presigned and extra headers would break the signature.
    # The read timeout only starts once the body is sent (urllib3 sends under the
    # connect timeout), so it bounds a stalled response, not the upload length.
    with open(full_path, "rb") as f:
        response = requests.put(url, data=f, timeout=(10, 300))
    # A 403 is not fatal: complete answers 404 if nothing was stored.
    if response.status_code != requests.codes.forbidden:
        response.raise_for_status()


def _upload_direct(  # noqa: PLR0913
    full_path: str,
    base_name: str,
    payload: dict[str, str],
    *,
    api_root: Optional[str],
    token: Optional[str],
) -> Optional[Any]:
    """Return the complete response, or None if the server has no init endpoint."""
    try:
        init = post(
            "user/file_upload_init/",
            {"orig_name": base_name, "size": os.path.getsize(full_path), **payload},
            extra_headers=_JSON,
            api_root=api_root,
            token=token,
        )
    except HTTPError as e:
        # post() raises HTTPError (via raise_for_status) on 404: an older server.
        if e.response is not None and e.response.status_code == requests.codes.not_found:
            return None
        raise
    _put_file(init["upload_url"], full_path)
    # A 404 from complete means nothing was stored and must propagate, not fall back.
    return post(
        "user/file_upload_complete/",
        {"token": init["token"]},
        extra_headers=_JSON,
        api_root=api_root,
        token=token,
    )


def upload_single_file(  # noqa: PLR0913
    full_path: str,
    file_name: Optional[str] = None,
    project_id: Optional[str] = None,
    description: Optional[str] = None,
    *,
    api_root: Optional[str] = None,
    token: Optional[str] = None,
) -> Any:
    base_name = os.path.basename(full_path)
    users_name = file_name or base_name

    payload = {'users_name': users_name}

    if project_id:
        payload['project_id'] = project_id

    if description:
        payload['users_desc'] = description

    if os.path.getsize(full_path) > DIRECT_UPLOAD_THRESHOLD:
        result = _upload_direct(full_path, base_name, payload, api_root=api_root, token=token)
        if result is not None:
            return result

    # Send bytes, not the open handle: post() retries, and requests reads a
    # handle to EOF on the first attempt, so every retry would upload an
    # empty file.
    with open(full_path, "rb") as f:
        data = f.read()

    return post(
        "user/file_upload/",
        files={users_name: (base_name, data)},
        payload=payload,
        api_root=api_root,
        token=token,
    )


def download_file(user_upload_id: str, destination_path: str, *, api_root: Optional[str] = None, token: Optional[str] = None):
    content = get(f"user/file_upload_get/{user_upload_id}/", api_root=api_root, token=token)

    # Write the content to the destination path
    # if there's a directory path in the destination path, create the directory
    destination_dir = os.path.dirname(destination_path)
    if destination_dir:
        os.makedirs(destination_dir, exist_ok=True)

    with open(destination_path, "wb") as f:
        f.write(content)
    return content
