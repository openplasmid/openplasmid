"""Console entry point for a single alignment request over standard streams."""

import sys


def _configureUtf8Stdio() -> None:
    for stream, errorMode in ((sys.stdin, "strict"), (sys.stdout, "strict"), (sys.stderr, "replace")):
        reconfigure = getattr(stream, "reconfigure", None)
        if callable(reconfigure):
            reconfigure(encoding="utf-8", errors=errorMode)


def main() -> int:
    """Dispatch only the two operations used by the desktop and Python callers."""
    _configureUtf8Stdio()
    arguments = sys.argv[1:]
    if arguments == ["pairwise"]:
        from openplasmid.operations.alignment import runPairwiseWorkerStdio

        perform = runPairwiseWorkerStdio
    elif arguments == ["shared-columns"]:
        from openplasmid.operations.multiple_alignment import runMultipleWorkerStdio

        perform = runMultipleWorkerStdio
    else:
        print("Choose pairwise or shared-columns.", file=sys.stderr)
        return 2
    try:
        perform()
    except (OSError, ValueError, TypeError, RuntimeError) as error:
        # The parent displays the last stderr line. Keep compiled/frozen unhandled
        # exception footers from replacing the actual engine/input diagnostic.
        print(str(error), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
