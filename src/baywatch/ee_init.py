"""Earth Engine authentication and initialisation."""
import os
from pathlib import Path

import ee

HIGH_VOLUME_URL = "https://earthengine-highvolume.googleapis.com"


def _load_dotenv(path: Path) -> None:
    """Tiny .env reader so we don't need python-dotenv."""
    if not path.exists():
        return
    for line in path.read_text().splitlines():
        line = line.strip()
        if line and not line.startswith("#") and "=" in line:
            key, value = line.split("=", 1)
            os.environ.setdefault(key.strip(), value.strip().strip('"').strip("'"))


def init(project: str | None = None, high_volume: bool = False) -> str:
    """Initialise Earth Engine with the project from the argument, EE_PROJECT env var or .env file."""
    _load_dotenv(Path(__file__).resolve().parents[2] / ".env")
    project = project or os.environ.get("EE_PROJECT")
    if not project or project == "your-project-id":
        raise RuntimeError(
            "No Earth Engine project set. Copy .env.example to .env and put your "
            "Cloud project ID in EE_PROJECT (e.g. EE_PROJECT=kgp-ews-yourname-2027)."
        )
    kwargs = {"project": project}
    if high_volume:
        kwargs["opt_url"] = HIGH_VOLUME_URL
    try:
        ee.Initialize(**kwargs)
    except Exception:
        ee.Authenticate()
        ee.Initialize(**kwargs)
    return project
