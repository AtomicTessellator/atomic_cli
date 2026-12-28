# AGENTS.md

## Writing code

- Write fully typed code: annotate every parameter and return type, and use `Optional[...]` for anything that can be `None`. Follow the existing `typing` style and keep code compatible with Python 3.10.
- Avoid `Any`, `cast()` and `# type: ignore` unless there is no reasonable alternative.
- Only write comments that explain something the code can't, such as a non-obvious constraint or workaround. Don't restate what the code does.

## After implementing

Run these and fix any failures before finishing:

```
ruff check atomict tests   # lint
ty check                   # type check
pytest                     # tests
```

`tox` runs everything CI runs: tests on Python 3.10-3.13, plus the lint and typecheck envs.
