"""
Each processing step (QC filtering, normalization, etc.) is controlled by an
explicit parameter dictionary. When a step completes, its parameters are
fingerprinted with an MD5 hash and stored in a JSON registry file alongside
the output files (e.g. ``all_runs_qc_parameters_with_hashes.json``). Output
directory names embed this hash, so every unique parameter combination
produces its own isolated directory without overwriting prior runs.

Downstream notebooks use :func:`get_matching_hashes` to query the registry
and retrieve the hashes that correspond to the parameter set currently in use.
Those hashes are then passed to :func:`get_h5ad_files` to locate the correct
input files without hard-coding paths. This allows parameter sweeps and reruns
to coexist safely on disk.

Typical usage in a notebook::

    from utils.utils import get_matching_hashes, get_h5ad_files

    matching_hashes = get_matching_hashes(json_path, **parameters)
    h5ad_dict = get_h5ad_files(
        data_path=results_path,
        file_suffix="_QC-filtered.h5ad",
        matching_hashes=matching_hashes,
    )
"""

import gzip
import hashlib
import json
import os
import re
from pathlib import Path

import pandas as pd


def get_matching_hashes(file_path, **params):
    """Return hash codes from a JSON registry that match all given parameters.

    The JSON registry maps hash codes to their associated parameter
    dictionaries. Parameters explicitly set to ``None`` in ``params`` are
    ignored during matching, allowing partial queries.

    Parameters
    ----------
    file_path : str
        Path to the JSON registry file
        (e.g. ``all_runs_qc_parameters_with_hashes.json``).
    **params
        Key-value pairs to match against stored parameter dictionaries.
        Pass ``None`` as a value to skip matching on that key.

    Returns
    -------
    list of str
        Hash codes whose stored parameters match all non-None entries in
        ``params``. Returns an empty list if no match is found.
    """
    with open(file_path, 'r') as f:
        data = json.load(f)

    return [
        hash_code
        for hash_code, stored_params in data.items()
        if all(
            stored_params.get(key) == value
            for key, value in params.items()
            if value is not None
        )
    ]


def split_string(fpath):
    """Extract the study ID from a file path using the year or 'unpubl' marker.

    Study IDs follow the convention ``{FirstAuthor}_{Year}`` or
    ``{FirstAuthor}_unpubl``. The file stem is split at the first occurrence
    of ``_{YYYY}_`` or ``_unpubl_`` to separate the study ID from the
    sample-specific suffix.

    Parameters
    ----------
    fpath : str or Path
        File path whose stem encodes a study ID and sample identifier,
        e.g. ``Mandrup_unpubl_C748_T1_decontX.h5ad``.

    Returns
    -------
    tuple of (str, str or None)
        ``(study_id, full_stem)`` when a year or 'unpubl' marker is found;
        ``(full_stem, None)`` when no marker is detected.

    Examples
    --------
    >>> split_string("Mandrup_unpubl_C748_T1_decontX.h5ad")
    ('Mandrup_unpubl', 'Mandrup_unpubl_C748_T1_decontX')
    >>> split_string("Emont_2022_sample1.h5ad")
    ('Emont_2022', 'Emont_2022_sample1')
    """
    sample_id = Path(fpath).stem
    match = re.search(r"(_\d{4}_|_unpubl_)", sample_id)
    if match:
        return sample_id[:match.end() - 1], sample_id
    return sample_id, None


def get_h5ad_files(
    data_path=None,
    study_id=None,
    data_directory=None,
    raw_or_filtered=None,
    file_suffix=None,
    matching_hashes=None,
):
    """Collect paths to h5ad files from a directory tree.

    Supports two search modes:

    **Standard mode** (``matching_hashes=None``):
        Walks ``data_path/{entry}/{data_directory}/[raw_or_filtered]/`` for
        each study directory and collects files ending with ``file_suffix``.
        If ``raw_or_filtered`` is provided and the subdirectory exists, it is
        preferred over ``data_directory`` directly.

    **Hash mode** (``matching_hashes`` provided):
        Searches ``data_path`` for directories whose names contain one of the
        supplied hash strings — these correspond to earlier processing runs
        with a specific parameter set. Expects exactly one file matching
        ``file_suffix`` per hash directory. The study ID is extracted from the
        directory name via :func:`split_string`.

    Parameters
    ----------
    data_path : str
        Root directory to search (e.g. ``data/`` or a results subdirectory).
    study_id : str or None
        Restrict standard-mode search to this study. Pass ``None`` to process
        all studies found in ``data_path``.
    data_directory : str or None
        Subdirectory within each study folder to search
        (e.g. ``"h5ad_filtered_doublets_T1"``). Standard mode only.
    raw_or_filtered : str or None
        Optional subdirectory within ``data_directory``
        (e.g. ``"filtered_feature_bc_matrix"``). Standard mode only.
    file_suffix : str or None
        Include only files ending with this suffix
        (e.g. ``"_QC-filtered.h5ad"``).
    matching_hashes : list of str or None
        Hash codes returned by :func:`get_matching_hashes`. Activates hash
        mode when provided.

    Returns
    -------
    dict
        Mapping of study ID → list of matching file paths (strings).
    """
    h5ad_files_dict = {}

    for entry in os.listdir(data_path):

        if matching_hashes:
            for hash_code in matching_hashes:
                if hash_code not in entry:
                    continue

                hash_dir = os.path.join(data_path, entry)
                if not os.path.isdir(hash_dir):
                    continue

                matches = list(Path(hash_dir).glob(f"*{file_suffix}"))
                if not matches:
                    raise FileNotFoundError(
                        f"No file matching '*{file_suffix}' found in {hash_dir}. "
                        "This may occur when multiple doublet-detection tools "
                        "(Scrublet, scDblFinder, scds) have produced ambiguous "
                        "or incomplete outputs for one or more samples."
                    )

                extracted_study_id = split_string(entry)[0]
                h5ad_files_dict.setdefault(extracted_study_id, []).append(
                    str(matches[0])
                )

        else:
            if study_id and entry != study_id:
                continue

            h5ad_path = os.path.join(data_path, entry, data_directory)
            if not os.path.isdir(h5ad_path):
                continue

            raw_filtered_path = os.path.join(h5ad_path, raw_or_filtered)
            search_path = (
                raw_filtered_path
                if os.path.exists(raw_filtered_path)
                else h5ad_path
            )
            if not os.path.isdir(search_path):
                continue

            h5ad_files_dict[entry] = [
                os.path.join(root, fname)
                for root, _, files in os.walk(search_path)
                for fname in files
                if fname.endswith(file_suffix)
            ]

    return h5ad_files_dict


def generate_study_hashes(adatalist, study_id, concat_study_path):
    """Fingerprint a set of processed AnnData objects and register them in the hash registry.

    Reads the per-sample hashes stored in ``adata.uns`` during preprocessing,
    combines them into a single study-level MD5 hash, and appends the result
    to ``all_datasets_with_hashes.json`` in ``concat_study_path``. Subsequent
    notebooks use :func:`get_matching_hashes` to retrieve this hash and locate
    the correct concatenated files.

    Parameters
    ----------
    adatalist : list of AnnData
        Processed AnnData objects for a single study. Each must have
        ``uns['processing_filtering_hash']`` and
        ``uns['processing_norm-hvg-dim_hash']`` set by earlier pipeline steps.
    study_id : str
        Study identifier (e.g. ``"Emont_2022"``).
    concat_study_path : str
        Directory where the concatenated h5ad and the JSON registry are saved.

    Returns
    -------
    str
        MD5 hex digest uniquely identifying this study's parameter combination.
    """
    per_sample_hashes = []
    for adata in adatalist:
        per_sample_hashes.extend([
            adata.uns.get('processing_filtering_hash'),
            adata.uns.get('processing_norm-hvg-dim_hash'),
        ])

    param_hash = hashlib.md5(str(sorted(per_sample_hashes)).encode()).hexdigest()

    json_path = os.path.join(concat_study_path, "all_datasets_with_hashes.json")
    if os.path.exists(json_path):
        with open(json_path, "r") as f:
            registry = json.load(f)
    else:
        registry = {}

    registry[param_hash] = {study_id: per_sample_hashes}

    with open(json_path, "w") as f:
        json.dump(registry, f, indent=4)

    return param_hash


def parse_gtf(gtf_path):
    """Parse a GTF annotation file and return a DataFrame of gene metadata.

    Handles both plain-text (``.gtf``) and gzip-compressed (``.gtf.gz``)
    files. Used during preprocessing to map Ensembl gene IDs to gene symbols
    and biotypes, enabling gene-type-based filtering (e.g. removing
    pseudogenes or non-coding RNA).

    Parameters
    ----------
    gtf_path : str
        Path to the ``.gtf`` or ``.gtf.gz`` annotation file
        (e.g. ``refdata-gex-GRCh38-2020-A/genes/genes.gtf``).

    Returns
    -------
    pandas.DataFrame
        DataFrame with columns ``gene_id``, ``gene_name``, ``gene_biotype``.
        One row per feature line in the GTF; values are ``None`` where an
        attribute is absent. Note: ``gene_biotype`` falls back to
        ``gene_type`` for GTFs that use that field name instead
        (e.g. GENCODE-formatted files).
    """
    genes = []
    open_func = gzip.open if gtf_path.endswith(".gz") else open

    with open_func(gtf_path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue

            fields = line.strip().split('\t')
            attr_dict = {}
            for attr in fields[8].split(";"):
                attr = attr.strip()
                if not attr:
                    continue
                key, value = attr.split(" ", 1)
                attr_dict[key] = value.strip('"')

            genes.append((
                attr_dict.get("gene_id"),
                attr_dict.get("gene_name"),
                attr_dict.get("gene_biotype") or attr_dict.get("gene_type"),
            ))

    return pd.DataFrame(genes, columns=["gene_id", "gene_name", "gene_biotype"])
