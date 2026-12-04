"""Run an archived deck in a new directory, then score the new ngspice trace."""
import argparse
import hashlib
import io
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import tempfile
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parent
NG_HASH = "5854f6506e3e54e0553b687401a5d82aec82229c2c28a93b7eb37b6e079dda84"
CARD_HASH = "b7cabd3ff4d7439bc5716d93a0f5aea8e0a75f3a8430db3ef85c35ca0440625a"
MODEL_HASH = "58a7f8b2e8746f26531b23529e60f7a6ed4181dc5a4e3f92f7fd0f0a5a296d35"
TAG_ARCHIVE_HASH = "79b4f34ee931bd64cffb7f0be46c48d331988981f6f20b783f9ee75ecac42487"
CARD_URL = ("https://raw.githubusercontent.com/INQUIRELAB/7nm-FinFet-Spiking-Neuron-Simulations/"
            "66ecfa3d8e56d9f8898f43be8fcdab157927e43b/SimulationModeling/asap7_TT_slvt.sp")
MODEL_URL = "https://github.com/dwarning/VA-Models/releases/download/v2.2/VA-Models-osdilibs.tar.gz"


def verified(data, digest, name):
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f"SHA-256 mismatch for {name}")
    return data


def fetch(url):
    with urlopen(url, timeout=90) as response:
        return response.read()


def stage_models(folder, coarse):
    if os.environ.get("FINFET_CARD"):
        card = Path(os.environ["FINFET_CARD"]).read_bytes()
    else:
        card = fetch(CARD_URL)
    if os.environ.get("FINFET_OSDI"):
        model = Path(os.environ["FINFET_OSDI"]).read_bytes()
    else:
        blob = verified(fetch(MODEL_URL), TAG_ARCHIVE_HASH, MODEL_URL)
        with tarfile.open(fileobj=io.BytesIO(blob), mode="r:gz") as archive:
            model = archive.extractfile("osdilibs/bsimcmg.osdi").read()
    folder.mkdir(parents=True, exist_ok=True)
    (folder / ("card.sp" if coarse else "card111.sp")).write_bytes(verified(card, CARD_HASH, "card"))
    (folder / ("device.osdi" if coarse else "bsimcmg111_osdi03.osdi")).write_bytes(
        verified(model, MODEL_HASH, "BSIM-CMG object"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=("table4", "table1", "ah_2meg", "lif_2meg", "base_2meg"))
    args = parser.parse_args()
    exe = shutil.which(os.environ.get("NG44", "ngspice"))
    if exe is None:
        parser.exit(2, "Install the pinned ngspice or set NG44 (see README.md).\n")
    exe = Path(exe).resolve()
    verified(exe.read_bytes(), NG_HASH, str(exe))
    variant = args.case.endswith("_2meg")
    source = ROOT / "data" / ("table3" if variant else "") / args.case
    parent = Path.cwd() / "regenerated"
    parent.mkdir(exist_ok=True)
    run = Path(tempfile.mkdtemp(prefix=args.case + "-", dir=parent))
    print(f"New run directory: {run}", flush=True)
    coarse = args.case == "table4"
    case_directory = {"table4": "target_legacy", "table1": "lif_finest"}.get(args.case, args.case)
    case = run / "results" / case_directory
    case.mkdir(parents=True)
    deck = "ah.cir" if coarse else "case.cir"
    shutil.copyfile(source / deck, case / deck)
    stage_models(case if coarse else run / "models", coarse)
    if not coarse:
        (run / "netlists").mkdir()
        shutil.copyfile(ROOT / "data/table1/blocks.inc", run / "netlists/blocks.inc")
    # Archived executable ran without a system spinit. Suppress site-specific startup.
    scripts = run / "empty-startup"
    scripts.mkdir()
    env = dict(os.environ, OMP_THREAD_LIMIT="1", SPICE_SCRIPTS=str(scripts), LC_ALL="C")
    command = [str(exe), "-b", "-n", deck]
    if os.environ.get("FINFET_QEMU"):
        command = [os.environ["FINFET_QEMU"], "-cpu", "Haswell-noTSX", *command]
    print(f"Simulator command: {command}", flush=True)
    log = case / "spice.log"
    with log.open("wb") as output:
        status = subprocess.run(command, cwd=case, env=env,
                                stdout=output, stderr=subprocess.STDOUT)
    transcript = log.read_text(errors="replace").lower()
    if status.returncode or any(word in transcript for word in ("aborted", "timestep too small", "fatal error")):
        raise SystemExit(f"Transient failed. Inspect {log}")
    print(f"Simulator log: {log}\nFresh waveform: {case / 'trace.txt'}", flush=True)
    # Replay validates the full stop time, finite samples and monotone time as well as the metrics.
    if variant:
        replay = [str(ROOT / "replay_table3.py"), "--case", args.case]
    else:
        replay = [str(ROOT / "replay.py"), args.case]
    return subprocess.call([sys.executable, *replay, "--trace", str(case / "trace.txt")])


if __name__ == "__main__":
    sys.exit(main())
