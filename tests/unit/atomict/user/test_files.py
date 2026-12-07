import json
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


@pytest.fixture
def direct(monkeypatch, upload_path):
    """Treat the small test file as large and record every post/put call."""
    from atomict.user import files

    monkeypatch.setattr(files, "DIRECT_UPLOAD_THRESHOLD", 1024)
    monkeypatch.setattr(files._put_file.retry, "sleep", lambda seconds: None)
    monkeypatch.setattr(post.retry, "sleep", lambda seconds: None)
    monkeypatch.setenv("AT_SERVER", "http://atomict.invalid")
    monkeypatch.setenv("AT_TOKEN", "token")

    calls = []
    post_statuses = []
    put_statuses = []

    def fake_post(url, data=None, headers=None, files=None, timeout=None):
        calls.append(("post", url, data, headers))
        status = post_statuses.pop(0)
        if url.endswith("file_upload_init/"):
            body = b'{"upload_url": "http://s3.invalid/obj?sig=1", "token": "tok", "expires_in": 60}'
        else:
            body = OK_BODY
        return _response(status, body if status == 200 else b"nope", url)

    def fake_put(url, data, headers=None, timeout=None):
        calls.append(("put", url, data.read(), headers, timeout, hasattr(data, "read")))
        return _response(put_statuses.pop(0), b"", url)

    monkeypatch.setattr("atomict.api.requests.post", fake_post)
    monkeypatch.setattr("atomict.user.files.requests.put", fake_put)
    return calls, post_statuses, put_statuses


def test_small_file_uses_legacy_path(fake_server, upload_path):
    statuses, sent = fake_server
    statuses.append(200)

    upload_single_file(upload_path)

    assert len(sent) == 1  # a single multipart POST, no init/put/complete


def test_large_file_uses_init_put_complete(direct, upload_path):
    calls, post_statuses, put_statuses = direct
    post_statuses.extend([200, 200])
    put_statuses.append(200)

    result = upload_single_file(upload_path, "sub/bands.dat", project_id="p1", description="d")

    assert result == {"status": "OK", "UserUpload": {"id": "abc"}}
    assert [c[0] for c in calls] == ["post", "put", "post"]
    init, put, complete = calls
    assert init[1].endswith("user/file_upload_init/")
    assert json.loads(init[2]) == {
        "orig_name": "bands.dat",
        "users_name": "sub/bands.dat",
        "size": len(CONTENT),
        "project_id": "p1",
        "users_desc": "d",
    }
    assert init[3]["Content-Type"] == "application/json"
    assert put[1] == "http://s3.invalid/obj?sig=1"
    assert put[2] == CONTENT and put[5] is True
    assert "Authorization" not in (put[3] or {})
    assert put[4] == (10, None)
    assert complete[1].endswith("user/file_upload_complete/")
    assert json.loads(complete[2]) == {"token": "tok"}
    assert complete[3]["Content-Type"] == "application/json"


def test_put_retries_on_5xx(direct, upload_path):
    calls, post_statuses, put_statuses = direct
    post_statuses.extend([200, 200])
    put_statuses.extend([503, 200])

    upload_single_file(upload_path)

    puts = [c for c in calls if c[0] == "put"]
    assert len(puts) == 2
    assert all(p[2] == CONTENT for p in puts)


def test_put_403_proceeds_to_complete(direct, upload_path):
    calls, post_statuses, put_statuses = direct
    post_statuses.extend([200, 200])
    put_statuses.append(403)

    upload_single_file(upload_path)

    assert calls[-1][1].endswith("user/file_upload_complete/")


def test_init_404_falls_back_to_legacy(direct, upload_path):
    calls, post_statuses, put_statuses = direct
    post_statuses.extend([404, 200])

    result = upload_single_file(upload_path)

    assert result == {"status": "OK", "UserUpload": {"id": "abc"}}
    assert [c[1].rsplit("/", 2)[-2] for c in calls] == ["file_upload_init", "file_upload"]
    assert not any(c[0] == "put" for c in calls)
