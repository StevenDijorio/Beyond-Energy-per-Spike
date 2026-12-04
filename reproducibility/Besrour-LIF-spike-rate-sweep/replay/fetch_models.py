"""Retrieve and verify the original simulator model inputs for fresh transients."""
import hashlib
import io
import os
from pathlib import Path
import tarfile
from urllib.request import urlopen

MODELS = Path(__file__).resolve().parent / "models"
CARD_URL = ("https://raw.githubusercontent.com/INQUIRELAB/7nm-FinFet-Spiking-Neuron-Simulations/"
            "66ecfa3d8e56d9f8898f43be8fcdab157927e43b/SimulationModeling/asap7_TT_slvt.sp")
OSDI_URL = "https://github.com/dwarning/VA-Models/releases/download/v2.2/VA-Models-osdilibs.tar.gz"
ARCHIVE_SHA = "79b4f34ee931bd64cffb7f0be46c48d331988981f6f20b783f9ee75ecac42487"
CARD_SHA = "b7cabd3ff4d7439bc5716d93a0f5aea8e0a75f3a8430db3ef85c35ca0440625a"
OSDI_SHA = "58a7f8b2e8746f26531b23529e60f7a6ed4181dc5a4e3f92f7fd0f0a5a296d35"


def verify(data, expected, source):
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"SHA-256 mismatch for {source}")
    return data


def download(url):
    with urlopen(url, timeout=90) as response:
        return response.read()


def fetch_models(destination):
    if "FINFET_CARD" in os.environ:
        card = Path(os.environ["FINFET_CARD"]).read_bytes()
    else:
        card = download(CARD_URL)
    if "FINFET_OSDI" in os.environ:
        model = Path(os.environ["FINFET_OSDI"]).read_bytes()
    else:
        blob = verify(download(OSDI_URL), ARCHIVE_SHA, OSDI_URL)
        with tarfile.open(fileobj=io.BytesIO(blob), mode="r:gz") as archive:
            model = archive.extractfile("osdilibs/bsimcmg.osdi").read()
    verify(card, CARD_SHA, "ASAP7 TT SLVT card")
    verify(model, OSDI_SHA, "BSIM-CMG OSDI object")
    destination.mkdir(parents=True, exist_ok=True)
    (destination / "card111.sp").write_bytes(card)
    (destination / "bsimcmg111_osdi03.osdi").write_bytes(model)
    print(f"Verified ASAP7 card and BSIM-CMG OSDI object in {destination}")


if __name__ == "__main__":
    fetch_models(MODELS)
