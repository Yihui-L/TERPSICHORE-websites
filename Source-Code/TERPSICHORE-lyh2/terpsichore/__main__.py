"""Command-line interface for TOML configurations."""
import argparse
import json
import os
from pathlib import Path
from .config import import_input, load_config


def main():
    parser = argparse.ArgumentParser(prog="terpsichore")
    sub = parser.add_subparsers(dest="command", required=True)
    for name in ("prepare","run","import-input"):
        command = sub.add_parser(name)
        command.add_argument("path", type=Path)
        command.add_argument("-o","--output", required=True, type=Path)
        if name == "import-input":
            command.add_argument("--format", choices=["vmec","vmec852","desc","fort18"], default="fort18")
            command.add_argument("--equilibrium", default="fort.18")
        if name == "run":
            command.add_argument("--device", choices=["cpu","warp-cpu","cuda"])
            command.add_argument("--solver", choices=["python","reference"])
            command.add_argument("--threads", type=int)
    args = parser.parse_args()
    if args.command == "import-input":
        if args.output.exists():
            parser.error("use a new TOML filename")
        import_input(args.path,args.output,format=args.format,equilibrium_path=args.equilibrium)
        return 0
    options = {k: getattr(args,k,None) for k in ("threads","solver","device")}
    # Set the pool capacity *before* NumPy/SciPy load. Increasing it at
    # runtime can crash older pthread OpenBLAS builds under heavy DGEMM.
    threads = options["threads"]
    if threads is None:
        threads = load_config(args.path)["runtime"]["threads"]
    if threads <= 0:
        parser.error("threads must be positive")
    for name in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS","OMP_NUM_THREADS"):
        os.environ[name] = str(threads)
    from .pipeline import run
    result = run(args.path,args.output,prepare_only=args.command == "prepare",**options)
    print(json.dumps(result,ensure_ascii=False,indent=2,default=lambda x:x.item()))
    return 0 if all(pair["accepted"] for pair in result.get("pairs",[])) else 2


if __name__ == "__main__":
    raise SystemExit(main())
