# SPDX-FileCopyrightText: PyPSA-Earth and PyPSA-Eur Authors
#
# SPDX-License-Identifier: AGPL-3.0-or-later

"""Resolve dataset metadata and versions from the data inventory."""

from pathlib import Path
from urllib.parse import urlsplit

import yaml

INVENTORY_PATH = (
    Path(__file__).resolve().parents[1] / "configs" / "datasources_url_map.yaml"
)


def resolve_dataset(entry: dict, version: str | None = None) -> dict:
    """Resolve shared and version-specific dataset metadata."""
    name = entry["name"]

    if "versions" not in entry:
        if version is not None:
            raise ValueError(f"Dataset '{name}' does not support version selection.")
        return entry.copy()

    versions = entry["versions"]
    default = entry.get("default_version")

    if default not in versions:
        raise ValueError(f"Invalid default version for dataset '{name}': {default}")

    selected = default if version is None else version

    if selected not in versions:
        raise ValueError(
            f"Unknown version '{selected}' for dataset '{name}'. "
            f"Available versions: {list(versions)}"
        )

    metadata = {
        key: value
        for key, value in entry.items()
        if key not in {"versions", "default_version"}
    }

    metadata.update(versions[selected])
    metadata["version"] = selected

    return metadata


def get_datasource_metadata(
    dataset_name: str,
    version: str | None = None,
    yaml_path: str | Path = INVENTORY_PATH,
) -> dict:
    """Return metadata for the requested or default dataset version."""
    with open(yaml_path, encoding="utf-8") as f:
        entries = yaml.safe_load(f)["source"]

    for entry in entries:
        if entry["name"] == dataset_name:
            return resolve_dataset(entry, version)

    raise KeyError(f"No entry named '{dataset_name}' found in {yaml_path}")


def resolve_databundle_sources(
    bundles: dict,
    dataset_versions: dict,
    tutorial: bool = False,
) -> dict:
    """Resolve inventory-backed databundles using configured dataset versions."""
    references = {
        bundle["datasource"]
        for bundle in bundles.values()
        if "datasource" in bundle and bundle.get("tutorial", False) == tutorial
    }

    unknown = set(dataset_versions) - references
    if unknown:
        raise ValueError(
            f"Dataset version overrides unavailable in this configuration: "
            f"{sorted(unknown)}"
        )

    resolved = {}

    for name, bundle in bundles.items():
        bundle = bundle.copy()

        if "datasource" in bundle:
            datasource = bundle["datasource"]
            metadata = get_datasource_metadata(
                datasource,
                version=dataset_versions.get(datasource),
            )

            output = Path(metadata["output"])

            filename = Path(urlsplit(metadata["url"]).path).name

            if output.name != filename:
                raise ValueError(
                    f"Output filename mismatch for dataset '{datasource}': "
                    f"expected {output.name}, got {filename}"
                )

            if bundle.get("unzip", False):
                raise ValueError(
                    "Inventory-backed archive extraction is not supported."
                )

            bundle["destination"] = str(output.parent)
            bundle["output"] = [str(output)]
            bundle["urls"] = {"direct": metadata["url"]}
            bundle["source_version"] = metadata["version"]
            bundle["source_checksum"] = metadata.get("checksum")

        resolved[name] = bundle

    return resolved


def verify_checksum(path: str | Path, checksum: str) -> None:
    """Verify a downloaded file against its expected checksum."""
    import hashlib

    algorithm, expected = checksum.split(":", 1)

    with open(path, "rb") as f:
        actual = hashlib.file_digest(f, algorithm).hexdigest()

    if actual.lower() != expected.lower():
        raise ValueError(
            f"Checksum mismatch for '{path}': " f"expected {expected}, got {actual}"
        )
