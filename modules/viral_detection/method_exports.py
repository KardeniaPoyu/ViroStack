"""Published method protocol compatibility value from this owner."""

from pathlib import Path

from control.modules import describe

DVF_PROTOCOL = describe(Path(__file__).resolve().parent)["method_tools"]["deepvirfinder"]["protocol"]
