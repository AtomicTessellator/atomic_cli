# Atomic Tessellator - CLI package

## Installation
```
pip install atomict

# ", with a git url
pip install git+https://github.com/AtomicTessellator/atomic_cli#egg=atomict

# Troubleshooting
If pip install is not working, try:
pip install --upgrade setuptools pip wheel
```

## Installation for devs
```
# installs pytest, ruff, ty and tox
pip install -e ".[dev]"
```

## Running tests
Tests run with tox, which builds the package, installs it into a clean
environment, and runs pytest against the installed copy rather than the
source folder.

```
tox                                           # Python 3.10-3.13, plus lint and typecheck
tox -e 3.12                                   # one Python version
tox -e 3.12 -- tests/unit/atomict/io -k tess  # extra args go to pytest
tox -e lint                                   # ruff only
tox -e typecheck                              # ty only
ruff check --fix atomict tests                # auto-fix lint findings
```

Python versions that aren't installed are downloaded automatically by tox-uv.

Enable verbose logging for debugging:

```
export AT_DEBUG=enabled
```

# CLI Usage

## Get a list of available commands

```$ tess```

![Alt text](img/tess.png?raw=true "tess")

You can get help for each command with `tess <command> --help`. This will print the command-specific help and options.
## Log in and store authentication token

```$ tess login```

This will prompt you for your username and password.

```$ tess token```

This command prints out your current token.


## Get a list of available projects

```$ tess project get```

![Alt text](img/at_project_get.png?raw=true "tess project get")

## Get a list of tasks

```$ tess task get```

![Alt text](img/at_task_get.png?raw=true "tess task get")

## Get tasks with a specific status

```$ tess task get --status completed```

![Alt text](img/at_task_get_completed.png?raw=true "tess task get --status completed")

## Configuration

Tab completion is available. Run the hidden command:

```tess completion```

This will print out the instructions for enabling tab completion for your shell.

