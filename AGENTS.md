# Instructions for AI agents

Follow [CONTRIBUTING.md](CONTRIBUTING.md): it has the setup, the checks to run before a pull request, and the
conventions for units, docstrings, the changelog and validation.

**Is this a maintainers' clone?** Check whether the branch `origin/internal` exists:

```bash
git branch -r --list origin/internal
```

If this prints nothing, there is nothing more to do. If it prints the branch, read the maintainers' workflow before you
commit, push or open a pull request:

```bash
git fetch origin
```

```bash
git show origin/internal:WORKFLOW.md
```

Where it differs from CONTRIBUTING.md, follow the workflow. Never merge that branch, push it to another remote, or
quote it in a public file, commit message, issue or pull request.
