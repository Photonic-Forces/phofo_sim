"""One step that pyproject.toml cannot state: CHANGELOG.md goes into the built package, as phofo_sim/CHANGELOG.md.

ps.load compares it with the changes a saved run knew of (phofo_sim/io/runs.py). In a clone, and so in an editable
install, the one in the root is read instead. Everything else about the package is in pyproject.toml.
"""

from pathlib import Path

from setuptools import setup
from setuptools.command.build_py import build_py


class BuildWithChangelog(build_py):
    def run(self):
        super().run()
        if not self.editable_mode:
            self.copy_file("CHANGELOG.md", str(Path(self.build_lib) / "phofo_sim" / "CHANGELOG.md"))


setup(cmdclass={"build_py": BuildWithChangelog})
