#!/usr/bin/env python3
"""Run, check or monitor the supplied baseline example."""

from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from scripts.dfn_runner import main


if __name__ == '__main__':
    try:
        if len(sys.argv) > 1 and sys.argv[1] == 'plot':
            sys.argv.pop(1)
            from scripts.plot_baseline import main as plot
            plot()
        else:
            main()
    except (ValueError, RuntimeError, OSError, KeyError, subprocess.TimeoutExpired) as exc:
        print('ERROR:', exc, file=sys.stderr)
        sys.exit(1)
