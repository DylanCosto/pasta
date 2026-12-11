"""Check the archives produced by cargo package --workspace --locked."""

import json
import subprocess
import tarfile
from pathlib import Path


def main():
    revision = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
    metadata = json.loads(subprocess.check_output(
        ["cargo", "metadata", "--locked", "--no-deps", "--format-version", "1"]
    ))
    packages = {pkg["name"]: pkg for pkg in metadata["packages"]}
    version = packages["pasta-hts"]["version"]
    directory = Path(metadata["target_directory"]) / "package"
    for name in ("pasta-hts", "ntools", "vtools"):
        package = packages[name]
        if package["version"] != version:
            raise SystemExit(f"{name} must match pasta-hts {version}")
        if name != "pasta-hts" and not any(
            dep["name"] == "pasta-hts" and dep["req"] == f"={version}"
            for dep in package["dependencies"]
        ):
            raise SystemExit(f"{name} must pin pasta-hts to ={version}")

        root = f"{name}-{version}"
        with tarfile.open(directory / f"{root}.crate") as archive:
            info = json.load(archive.extractfile(f"{root}/.cargo_vcs_info.json"))
            if info["git"]["sha1"] != revision or info["git"].get("dirty"):
                raise SystemExit(f"{root} was not packaged from a clean {revision}")
            for path in [Path("LICENSE"), Path("NOTICE"), *Path("licenses").glob("*")]:
                if archive.extractfile(f"{root}/{path}").read() != path.read_bytes():
                    raise SystemExit(f"{root} has a different {path}")
        print(f"Verified {root} at {revision}")


if __name__ == "__main__":
    main()
