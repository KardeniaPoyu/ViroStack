#!/usr/bin/env python3
"""Publish the feature merge and compatibility products for one configured summary."""

import sys


def main(argv=None):
    arguments = sys.argv[1:] if argv is None else argv
    if any(arg == "--retained-inputs" or arg.startswith("--retained-inputs=") for arg in arguments):
        from retained_build import main as publish_retained

        return publish_retained(arguments)
    from assemble import main as publish_declared

    return publish_declared(arguments)


if __name__ == "__main__":
    main()
