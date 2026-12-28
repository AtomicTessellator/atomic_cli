import json

import pytest
from click.testing import CliRunner

from atomict.cli.main import cli

EMPTY_PAGE = {"count": 0, "next": None, "results": []}


@pytest.fixture
def server(fake_server):
    fake_server.respond("GET", "/api/project/", EMPTY_PAGE)
    return fake_server


def _run(*args, input=None):
    return CliRunner().invoke(cli, list(args), input=input)


def test_prompts_for_credentials_when_no_token_is_saved(server, saved_token):
    server.respond("POST", "/api-auth/", {"token": "new-token"})

    result = _run("project", "get", input="atomict\nsecret\n")

    assert result.exit_code == 0, result.output
    (login,) = server.requests_to("POST", "/api-auth/")
    assert login["json"] == {"username": "atomict", "password": "secret"}
    (listing,) = server.requests_to("GET", "/api/project/")
    assert listing["headers"]["Authorization"] == "Token new-token"
    assert saved_token() == "new-token"


def test_uses_env_credentials_without_prompting(server, saved_token, monkeypatch):
    monkeypatch.setenv("AT_USER", "env-user")
    monkeypatch.setenv("AT_PASS", "env-pass")
    server.respond("POST", "/api-auth/", {"token": "env-token"})

    result = _run("project", "get")

    assert result.exit_code == 0, result.output
    assert "Enter your" not in result.output
    assert server.requests_to("POST", "/api-auth/")[0]["json"] == {"username": "env-user", "password": "env-pass"}
    assert saved_token() == "env-token"


def test_reuses_saved_token_without_logging_in(server, config_file):
    config_file.write_text(json.dumps({"token": "saved-token"}))

    result = _run("project", "get")

    assert result.exit_code == 0, result.output
    assert server.requests_to("POST", "/api-auth/") == []
    assert server.requests_to("GET", "/api/project/")[0]["headers"]["Authorization"] == "Token saved-token"


def test_rejected_credentials_exit_without_saving_a_token(server, saved_token):
    server.respond("POST", "/api-auth/", {"error": "Invalid credentials"}, status=401)

    result = _run("project", "get", input="atomict\nwrong\n")

    assert result.exit_code == 1
    assert "Authentication failed" in result.stderr
    assert server.requests_to("GET", "/api/project/") == []
    assert saved_token() is None
