# Siconos is a program dedicated to modeling, simulation and control
# of non smooth dynamical systems.
#
# Copyright 2026 INRIA.
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
# http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#
"""Execute a notebook, as a test: fails if a cell raises.

Usage: run_notebook.py <notebook.ipynb> [timeout per cell, s]

The directory of the notebook (its data and python modules) is copied into the current
directory, and the notebook runs there, so that the sources are never modified. The
executed notebook (with its outputs) is saved next to the copy, as executed_<name>.ipynb.
"""

import shutil
import sys
from pathlib import Path

import nbformat
from nbclient import NotebookClient
from nbclient.exceptions import CellExecutionError


def main():
    source = Path(sys.argv[1]).resolve()
    timeout = int(sys.argv[2]) if len(sys.argv) > 2 else 600
    work_dir = Path.cwd() / source.parent.name
    if work_dir.exists():
        shutil.rmtree(work_dir)
    shutil.copytree(source.parent, work_dir)
    # notebooks may show pictures of a figures directory next to theirs
    figures = source.parent.parent / "figures"
    if figures.is_dir() and not (Path.cwd() / "figures").exists():
        shutil.copytree(figures, Path.cwd() / "figures")

    notebook = nbformat.read(work_dir / source.name, as_version=4)
    client = NotebookClient(
        notebook,
        timeout=timeout,
        kernel_name="python3",
        resources={"metadata": {"path": str(work_dir)}},
    )
    try:
        client.execute()
        status = 0
    except CellExecutionError as error:
        print(error, file=sys.stderr)
        status = 1
    nbformat.write(notebook, work_dir / f"executed_{source.name}")
    return status


if __name__ == "__main__":
    sys.exit(main())
