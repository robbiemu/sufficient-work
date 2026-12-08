"""Input bindings for the independent key reproduction scripts."""
import os
from pathlib import Path


def folder(name, default):
    return Path(os.environ.get(name, default)).expanduser().resolve()


ROOT=folder("K_REPO",Path.cwd())
PACKET=folder("K_PLANES","key-planes")
CENTERED=folder("K_CENTERED","centered-values")
WORK=folder("K_REVIEW_OUT",Path(__file__).parent)
DEV_CAPS=folder("K_DEV_CAPTURES","development-captures")
DEV_STORES=folder("K_DEV_STORES","development-stores")
FOURTH_CAPS=folder("K_FOURTH_CAPTURES","fourth-captures")
FOURTH_STORES=folder("K_FOURTH_STORES","fourth-stores")
FIFTH_CAPS=folder("K_FIFTH_CAPTURES","fifth-captures")
FIFTH_STORES=folder("K_FIFTH_STORES","fifth-stores")
