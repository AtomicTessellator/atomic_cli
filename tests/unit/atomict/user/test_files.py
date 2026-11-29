import re

import pytest
import requests

from atomict.api import post
from atomict.user.files import upload_single_file

CONTENT = bytes(range(256)) * 168  # ~43 kB, like the file from the original failure
OK_BODY = b'{"status": "OK", "UserUpload": {"id": "abc"}}'


def _response(status_code, body, url):
    response = requests.Response()
    response.status_code = status_code
    response._content = body
    response.url = url
    return response


def _multipart_parts(prepared):
    """Return {field name: (filename, data)} for a prepared multipart request."""
    boundary = prepared.headers["Content-Type"].split("boundary=")[1].encode()
    parts = {}
    for chunk in prepared.body.split(b"--" + boundary)[1:-1]:
        head, _, data = chunk.partition(b"\r\n\r\n")
        name = re.search(rb'[; ]name="([^"]*)"', head)
        filename = re.search(rb'filename="([^"]*)"', head)
        parts[name.group(1).decode() if name else None] = (
            filename.group(1).decode() if filename else None,
            data[:-2],  # drop the CRLF that ends the part
        )
    return parts


@pytest.fixture
def fake_server(monkeypatch):
    """Replace requests.post with a fake that answers with the queued status codes.

    Each call is encoded by requests itself, so an open file handle is read
    the same way a real upload would read it.
    """
    statuses = []
    sent = []

    def fake_post(url, data=None, headers=None, files=None, timeout=None):
        request = requests.Request(
            "POST", url, data=data, headers=headers, files=files
        )
        sent.append(_multipart_parts(request.prepare()))
        status = statuses.pop(0)
        return _response(status, OK_BODY if status == 200 else b"Bad Gateway", url)

    monkeypatch.setattr("atomict.api.requests.post", fake_post)
    monkeypatch.setattr(post.retry, "sleep", lambda seconds: None)
    monkeypatch.setenv("AT_SERVER", "http://atomict.invalid")
    monkeypatch.setenv("AT_TOKEN", "token")
    return statuses, sent


@pytest.fixture
def upload_path(tmp_path):
    path = tmp_path / "bands.dat"
    path.write_bytes(CONTENT)
    return str(path)


def test_upload_single_file_resends_full_content_on_retry(fake_server, upload_path):
    statuses, sent = fake_server
    statuses.extend([502, 200])

    result = upload_single_file(upload_path, "/sub/bands.dat", project_id="p1")

    assert result == {"status": "OK", "UserUpload": {"id": "abc"}}
    assert len(sent) == 2
    for attempt in sent:
        assert attempt["/sub/bands.dat"] == ("bands.dat", CONTENT)
        assert attempt["users_name"] == (None, b"/sub/bands.dat")
        assert attempt["project_id"] == (None, b"p1")


def test_upload_single_file_without_file_name_uses_basename(fake_server, upload_path):
    statuses, sent = fake_server
    statuses.append(200)

    upload_single_file(upload_path)

    assert sent == [
        {
            "bands.dat": ("bands.dat", CONTENT),
            "users_name": (None, b"bands.dat"),
        }
    ]
