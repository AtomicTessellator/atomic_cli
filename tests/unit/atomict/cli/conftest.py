import json

import httpx
import pytest

from atomict.cli.core import config


class FakeServer:
    """Answers APIClient requests with canned JSON and records every request."""

    url = "http://atomict.invalid"

    def __init__(self):
        self.routes = {}
        self.requests = []

    def respond(self, method, path, body, status=200):
        self.routes[(method, path)] = (status, body)

    def requests_to(self, method, path):
        return [r for r in self.requests if (r["method"], r["path"]) == (method, path)]

    def handle(self, request: httpx.Request) -> httpx.Response:
        self.requests.append({
            "method": request.method,
            "path": request.url.path,
            "headers": request.headers,
            "json": json.loads(request.content) if request.content else None,
        })
        status, body = self.routes.get((request.method, request.url.path), (404, {"detail": "Not found"}))
        return httpx.Response(status, json=body)


@pytest.fixture
def fake_server(monkeypatch):
    """Route every APIClient request through a FakeServer instead of the network."""
    server = FakeServer()
    real_client = httpx.Client
    monkeypatch.setattr(
        "atomict.cli.core.client.httpx.Client",
        lambda **kwargs: real_client(transport=httpx.MockTransport(server.handle), **kwargs),
    )
    monkeypatch.setenv("AT_SERVER", server.url)
    return server


@pytest.fixture
def config_file(monkeypatch, tmp_path):
    """Point the CLI at an empty config dir and clear credentials from the environment."""
    monkeypatch.setattr(config, "CONFIG_DIR", tmp_path)
    monkeypatch.setattr(config, "CONFIG_FILE", tmp_path / "config.json")
    for var in ("AT_USER", "AT_PASS", "AT_TOKEN"):
        monkeypatch.delenv(var, raising=False)
    return tmp_path / "config.json"


@pytest.fixture
def saved_token(config_file):
    """Return a function that reads the token currently saved in the config file."""
    return lambda: json.loads(config_file.read_text())["token"] if config_file.exists() else None
