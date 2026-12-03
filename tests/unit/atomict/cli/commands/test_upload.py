import json
from unittest.mock import MagicMock

import click
import pytest
import requests
from click.testing import CliRunner

from atomict.cli.commands import upload


@pytest.fixture
def fake_post(monkeypatch):
    calls = []

    def _post(url, data=None, headers=None, files=None, timeout=None):
        calls.append({"url": url, "data": data, "headers": headers, "files": files})
        response = requests.Response()
        response.status_code = 200
        response._content = json.dumps(
            {"status": "OK", "UserUpload": {"id": "upload-1", "orig_name": "Al.cif"}}
        ).encode()
        return response

    monkeypatch.setattr(requests, "post", _post)
    client = MagicMock(base_url="https://example.test", token="tok")
    monkeypatch.setattr(upload, "get_client", lambda: client)
    return calls


def test_create_uploads_file_with_cli_credentials(fake_post, tmp_path):
    path = tmp_path / "Al.cif"
    path.write_bytes(b"data_Al")

    result = CliRunner().invoke(
        upload.upload_group,
        ["create", str(path), "--name", "aluminium", "--description", "fcc Al", "--project", "p-1"],
    )

    assert result.exit_code == 0, result.output
    assert "upload-1" in click.unstyle(result.output)
    (call,) = fake_post
    assert call["url"] == "https://example.test/user/file_upload/"
    assert call["headers"]["Authorization"] == "Token tok"
    assert call["data"] == {"users_name": "aluminium", "project_id": "p-1", "users_desc": "fcc Al"}
    assert call["files"] == {"aluminium": ("Al.cif", b"data_Al")}


def test_create_json_output(fake_post, tmp_path):
    path = tmp_path / "Al.cif"
    path.write_bytes(b"data_Al")

    result = CliRunner().invoke(upload.upload_group, ["create", str(path), "--json-output"])

    assert result.exit_code == 0, result.output
    assert json.loads(click.unstyle(result.output)) == {"id": "upload-1", "orig_name": "Al.cif"}
    assert fake_post[0]["data"] == {"users_name": "Al.cif"}


def test_create_rejects_missing_file(fake_post, tmp_path):
    result = CliRunner().invoke(upload.upload_group, ["create", str(tmp_path / "missing.cif")])

    assert result.exit_code != 0
    assert fake_post == []
