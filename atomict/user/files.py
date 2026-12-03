import os
from typing import Optional

from atomict.api import get, post


def upload_single_file(  # noqa: PLR0913
    full_path: str,
    file_name: Optional[str] = None,
    project_id: Optional[str] = None,
    description: Optional[str] = None,
    *,
    api_root: Optional[str] = None,
    token: Optional[str] = None,
):
    base_name = os.path.basename(full_path)
    users_name = file_name or base_name

    payload = {'users_name': users_name}

    if project_id:
        payload['project_id'] = project_id

    if description:
        payload['users_desc'] = description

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
