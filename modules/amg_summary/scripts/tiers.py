"""Write the compatibility table through its dedicated module entrypoint."""

import sys
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parents[3] / "workflow/scripts"
sys.path[:0] = [str(SCRIPTS), str(SCRIPTS / "summary")]
from summary.extensions import main  # noqa: E402

if __name__ == "__main__":
    main(fixed_mode="amg-summary")
