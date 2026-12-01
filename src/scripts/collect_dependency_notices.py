"""Collect installed vcpkg licence evidence, not a legal approval or DLL usage proof.

SPDX-License-Identifier: GPL-3.0-or-later
"""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import tempfile

DIRECT = {"qtbase", "vtk", "cgal", "openvdb", "cgns"}


def copy_evidence(source, target):
    # Shared-checkout licences can be read-only. Replace a previous copy rather
    # than opening it for writing, so collecting again remains safe and works.
    with tempfile.NamedTemporaryFile(dir=target.parent, delete=False) as stream:
        temporary = Path(stream.name)
    try:
        shutil.copy2(source, temporary)
        temporary.replace(target)
    finally:
        temporary.unlink(missing_ok=True)


def linux_system_wrapper(installed, triplet, fields, output):
    """Recognize known empty Linux ports only when their owned files agree."""
    name = fields['Package']
    if 'linux' not in triplet.split('-') or name not in {'opengl', 'libiconv', 'pthreads', 'pthread', 'dirent'}:
        return None
    inventory = installed / 'vcpkg/info' / f"{name}_{fields['Version']}_{triplet}.list"
    if not inventory.is_file():
        return None
    allowed = {f'{triplet}/share/{name}/{file}' for file in ('vcpkg.spdx.json', 'vcpkg_abi_info.txt')}
    if name == 'opengl':
        allowed.add(f'{triplet}/share/opengl/usage')
    if name == 'libiconv':
        allowed.add(f'{triplet}/share/iconv/vcpkg-cmake-wrapper.cmake')
    owned = {line for line in inventory.read_text(encoding='utf-8').splitlines() if line and not line.endswith('/')}
    if not owned or not owned <= allowed or f'{triplet}/share/{name}/vcpkg.spdx.json' not in owned:
        return None
    if not all((installed / file).is_file() for file in owned):
        return None
    # A share directory can contain files owned by another port (e.g. the
    # OpenGL registry); use this port's inventory, not the directory contents.
    target = output / 'package-inventories' / inventory.name
    target.parent.mkdir(parents=True, exist_ok=True)
    copy_evidence(inventory, target)
    return {'classification': 'system-library-or-dependency-alias',
            'basis': 'Known Linux wrapper; owned files contain only metadata, usage or a CMake wrapper',
            'inventory': str(target.relative_to(output)),
            'sha256': hashlib.sha256(inventory.read_bytes()).hexdigest(),
            'owned_files': sorted(owned), 'system_library_notices_collected': False}


def collect(installed, triplet, output, repo, stage=None, vcpkg_root=None):
    status_file = installed / "vcpkg/status"
    # Do not silently turn an absent/partial package restore into an empty report.
    status_text = status_file.read_text(encoding="utf-8")
    records = []
    for paragraph in status_text.split("\n\n"):
        fields = dict(line.split(": ", 1) for line in paragraph.splitlines() if ": " in line and not line.startswith(" "))
        if fields.get("Architecture") != triplet or fields.get("Status") != "install ok installed" or "Feature" in fields:
            continue
        name = fields["Package"]
        share = installed / triplet / "share" / name
        destination = output / "licenses" / name
        evidence = []
        if share.is_dir():
            for source in share.rglob("*"):
                relative = source.relative_to(share)
                if source.is_file() and any(any(key in part.lower() for key in ("copyright", "licens", "copying", "notice")) for part in relative.parts):
                    target = destination / relative
                    target.parent.mkdir(parents=True, exist_ok=True)
                    copy_evidence(source, target)
                    evidence.append({"file": str(target.relative_to(output)), "sha256": hashlib.sha256(source.read_bytes()).hexdigest()})
        spdx = share / "vcpkg.spdx.json"
        metadata_licenses = []
        if spdx.is_file():
            destination.mkdir(parents=True, exist_ok=True)
            copy_evidence(spdx, destination / spdx.name)
            data = json.loads(spdx.read_text(encoding="utf-8"))
            metadata_licenses = [{"name": p.get("name"), "declared": p.get("licenseDeclared"), "concluded": p.get("licenseConcluded")}
                                 for p in data.get("packages", [])]
        # This internal port installs a vcpkg CMake wrapper, not Boost runtime
        # code. Its SPDX recipe identifies MIT; collect the owning vcpkg licence
        # rather than treating metadata as a substitute for a licence text.
        if name == "boost-uninstall" and not evidence and vcpkg_root and any(
                p["name"] == name and p["concluded"] == "MIT" for p in metadata_licenses):
            source = vcpkg_root / "LICENSE.txt"
            target = destination / "vcpkg-LICENSE.txt"
            target.parent.mkdir(parents=True, exist_ok=True)
            copy_evidence(source, target)
            evidence.append({"file": str(target.relative_to(output)), "source": str(source),
                             "basis": "Internal vcpkg build-helper recipe; SPDX licenseConcluded MIT",
                             "sha256": hashlib.sha256(source.read_bytes()).hexdigest()})
        relationship = "build-only" if name == "boost-uninstall" else (
            "direct" if name in DIRECT else "transitive-or-build-tool")
        wrapper = linux_system_wrapper(installed, triplet, fields, output) if not evidence else None
        records.append({"component": name, "version": fields.get("Version"), "port_version": fields.get("Port-Version", "0"),
                        "triplet": triplet, "relationship": relationship,
                        "runtime_use_proven": False, "license_evidence": evidence,
                        "metadata_licenses": metadata_licenses, "no_library_payload": wrapper,
                        "review_required": True})
    if not records:
        raise RuntimeError("No installed packages found for " + triplet)
    project = output / "licenses/engrid"
    project.mkdir(parents=True, exist_ok=True)
    for source in (repo / "licence.txt", repo / "gpl.txt", repo / "fdl-1.3.txt", repo / "src/tetgen/LICENSE"):
        copy_evidence(source, project / ("TetGen-LICENSE" if source.name == "LICENSE" else source.name))
    manifest = json.loads((repo / "src/vcpkg.json").read_text(encoding="utf-8"))
    payload = []
    if stage:
        for source in stage.rglob("*"):
            if source.is_file():
                payload.append({"file": str(source.relative_to(stage)), "bytes": source.stat().st_size,
                                "sha256": hashlib.sha256(source.read_bytes()).hexdigest()})
    report = {"schema": 1, "baseline": manifest["builtin-baseline"], "triplet": triplet,
              "scope": "Installed package metadata; package presence is not proof of binary/runtime use",
              "dependencies": sorted(records, key=lambda r: r["component"]), "staged_files": payload}
    output.mkdir(parents=True, exist_ok=True)
    (output / "dependencies.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    missing = [r["component"] for r in records if not r["license_evidence"] and not r["no_library_payload"]]
    print(f"Collected {len(records)} package records into {output}")
    if missing:
        raise RuntimeError("Missing licence evidence: " + ", ".join(missing))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--installed-dir", type=Path, required=True)
    parser.add_argument("--triplet", required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--stage", type=Path)
    parser.add_argument("--vcpkg-root", type=Path, help="Owning vcpkg checkout for internal build-helper licence evidence")
    args = parser.parse_args()
    collect(args.installed_dir, args.triplet, args.output, Path(__file__).resolve().parents[2], args.stage, args.vcpkg_root)


if __name__ == "__main__":
    main()
