# cli/commands/upload.py
from typing import Optional

import click
from rich.console import Console

from atomict.cli.commands.common import create_table
from atomict.cli.commands.helpers import format_datetime
from atomict.cli.core.client import get_client
from atomict.cli.core.utils import get_pagination_info
from atomict.user.files import upload_single_file

console = Console()


@click.group(name="upload")
def upload_group():
    """Manage file uploads"""
    pass


@upload_group.command()
@click.argument("file_path", type=click.Path(exists=True, dir_okay=False))
@click.option("--name", help="Display name for the upload (default: the file name)")
@click.option("--description", help="Description of the file")
@click.option("--project", "project_id", help="Project ID to associate the upload with")
@click.option("--json-output", is_flag=True, help="Output in JSON format")
def create(
    file_path: str,
    name: Optional[str] = None,
    description: Optional[str] = None,
    project_id: Optional[str] = None,
    json_output: bool = False,
):
    """Upload a file"""
    client = get_client()

    result = upload_single_file(
        file_path,
        file_name=name,
        project_id=project_id,
        description=description,
        api_root=client.base_url,
        token=client.token,
    )
    upload = result["UserUpload"]

    if json_output:
        console.print_json(data=upload)
        return

    console.print(f"[green]Uploaded {upload['orig_name']}[/green]")
    console.print(f"Upload ID: {upload['id']}")


@upload_group.command()
@click.option("--limit", type=int, help="Number of results to return")
@click.option("--type", "file_type", help="Filter by file type")
@click.option("--json-output", is_flag=True, help="Output in JSON format")
@click.option("--all", "fetch_all", is_flag=True, help="Fetch all results")
def get(limit: Optional[int], file_type: Optional[str], json_output: bool = False, fetch_all: bool = False):
    """Get uploaded files"""
    params = {}
    if limit:
        params["limit"] = limit
    if file_type:
        params["type"] = file_type

    client = get_client()
    
    if fetch_all:
        results = client.get_all("/api/user-upload/", params)
    else:
        results = client.get("/api/user-upload/", params)

    if json_output:
        console.print_json(data=results)
        return

    columns = [
        ("ID", "id", None),
        ("Filename", "orig_name", None),
        ("Type", "type", None),
        ("Size", "size", None),
        ("Uploaded", "uploaded", format_datetime),
    ]
    items, footer_string = get_pagination_info(results)

    table = create_table(
        columns=columns, items=items, title="Uploads", caption=footer_string
    )

    console.print(table)
