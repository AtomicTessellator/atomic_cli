import click
from rich.console import Console

from ..core.client import APIClient
from ..core.config import Config, CONFIG_FILE


@click.command(name="login",
               help=f"""Log in to your account and store an authentication token to {CONFIG_FILE}.
                       Previous tokens will be overwritten.""")
@click.option("--username", prompt=True)
@click.option("--password", prompt=True, hide_input=True)
def _login(username: str, password: str):
    token = APIClient().login(username, password)
    Config().save_token(token)
    Console().print("[green]✓ Successfully logged in![/green]")
