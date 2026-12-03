from click.testing import CliRunner

from atomict.cli.main import cli


def _login(input="atomict\nsecret\n"):
    return CliRunner().invoke(cli, ["login"], input=input)


def test_login_saves_token(fake_server, saved_token):
    fake_server.respond("POST", "/api-auth/", {"token": "new-token"})

    result = _login()

    assert result.exit_code == 0, result.output
    assert "Successfully logged in" in result.output
    assert fake_server.requests_to("POST", "/api-auth/")[0]["json"] == {"username": "atomict", "password": "secret"}
    assert saved_token() == "new-token"


def test_login_overwrites_previous_token(fake_server, config_file, saved_token):
    config_file.write_text('{"token": "old-token"}')
    fake_server.respond("POST", "/api-auth/", {"token": "new-token"})

    result = _login()

    assert result.exit_code == 0, result.output
    assert saved_token() == "new-token"


def test_login_sends_user_to_browser_when_server_redirects(fake_server, saved_token):
    fake_server.respond("POST", "/api-auth/", {"redirect": "verify_email"})

    result = _login()

    assert result.exit_code == 1
    assert "verify_email" in result.stderr
    assert f"{fake_server.url}/login" in result.stderr
    assert saved_token() is None


def test_login_fails_when_no_token_is_returned(fake_server, saved_token):
    fake_server.respond("POST", "/api-auth/", {})

    result = _login()

    assert result.exit_code == 1
    assert "failed to authenticate" in result.stderr.lower()
    assert saved_token() is None
