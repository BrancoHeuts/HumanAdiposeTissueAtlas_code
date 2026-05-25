"""
The Human Cell Atlas defines a "Tier 1" metadata schema — a standardised set
of fields that every contributing dataset must provide to enable cross-atlas
integration and discovery. Fields span three levels:

* **Dataset** — sequencing platform, alignment software, reference genome,
  ambient correction and doublet detection methods, protocol URL, etc.
* **Donor** — organism, sex, age range, manner of death, development stage.
* **Sample** — tissue type and ontology term, disease status, dissociation
  protocol, library preparation batch, collection site and year, etc.

For this atlas, each study's Tier 1 metadata is stored in a per-study Excel
file with four sheets:

1. ``Tier 1 Dataset Metadata`` — one row per dataset (study).
2. ``Tier 1 Donor Metadata`` — one row per donor.
3. ``Tier 1 Sample Metadata`` — one row per sequencing sample.
4. ``Tier 1 Celltype Metadata`` — one row per barcode, containing cell type
   annotations provided by the original study authors. This sheet is optional
   and variable in column structure; it is used as a reference during the
   harmonization step.

:class:`TierOnedata` reads these sheets, validates their structure, and
populates ``adata.obs`` with the merged donor + sample + dataset fields so that
every cell carries the full Tier 1 provenance required for HCA submission.

Typical usage::

    from metadata.Tier1Metadata import TierOnedata

    t1 = TierOnedata(
        tier1_path="data/Emont_2022/Emont_2022_tier1_metadata.xlsx",
        dataset_id="Emont_2022",
        sample_id="Emont_2022_SAT1",
        adata_object=adata,
    )
    t1.populate_metadata()
"""

import pandas as pd
from pathlib import Path


class TierOnedata:
    """Load, validate, and apply HCA Tier 1 metadata to an AnnData object.

    On construction the Excel file is opened, all four sheets are validated
    against their expected column sets, and the data rows (below the
    instruction marker) are parsed into an internal dictionary. Call
    :meth:`populate_metadata` to write the fields into ``adata.obs``.

    Parameters
    ----------
    tier1_path : str or Path
        Path to the per-study Tier 1 Excel file.
    dataset_id : str
        Study identifier matching the ``dataset_id`` column in the
        "Tier 1 Dataset Metadata" sheet (e.g. ``"Emont_2022"``).
    sample_id : str
        Sample identifier matching the ``sample_id`` column in the
        "Tier 1 Sample Metadata" sheet (e.g. ``"Emont_2022_SAT1"``).
    adata_object : anndata.AnnData
        AnnData object to populate. Modified in-place by
        :meth:`populate_metadata`.

    Attributes
    ----------
    donor_id : str
        Resolved after :meth:`get_metadata` is called on the sample sheet;
        used to look up the matching donor row.
    tier1_dict : dict
        Parsed sheet data keyed by sheet name, populated during ``__init__``.
    """

    def __init__(self, tier1_path, dataset_id, sample_id, adata_object):
        self.tier1_path = tier1_path
        self.dataset_id = dataset_id
        self.sample_id  = sample_id
        self.donor_id   = ""
        self.adata      = adata_object
        self.tier1_dict = {}
        self.required_columns = {
            "Tier 1 Dataset Metadata": [
                "dataset_id",
                "consortia",
                "study_pi",
                "contact_email",
                "batch_condition",
                "default_embedding",
                "sequencing_platform",
                "assay_ontology_term",
                "assay_ontology_term_id",
                "reference_genome",
                "alignment_software",
                "intron_inclusion",
                "ambient_count_correction",
                "doublet_detection",
                "sequenced_fragment",
                "gene_annotation_version",
                "comments",
                "description",
                "publication_doi",
                "protocol_url",
            ],
            "Tier 1 Donor Metadata": [
                "donor_id",
                "dataset_id",
                "organism_ontology_term_id",
                "manner_of_death",
                "sex_ontology_term",
                "sex_ontology_term_id",
            ],
            "Tier 1 Sample Metadata": [
                "sample_id",
                "donor_id",
                "dataset_id",
                "tissue_ontology_term",
                "tissue_ontology_term_id",
                "tissue_free_text",
                "sample_source",
                "sample_collection_method",
                "tissue_type",
                "sampled_site_condition",
                "disease_ontology_term",
                "disease_ontology_term_id",
                "sample_preservation_method",
                "suspension_type",
                "is_primary_data",
                "age_range",
                "development_stage_ontology_term_id",
                "dissociation_protocol",
                "cell_enrichment",
                "sample_collection_year",
                "library_id",
                "library_id_repository",
                "library_preparation_batch",
                "library_sequencing_run",
                "sample_collection_site",
                "sample_collection_relative_time_point",
                "cell_number_loaded",
                "cell_viability_percentage",
                "institute",
                "author_batch_notes",
            ],
            "Tier 1 Celltype Metadata": [],
        }

        with pd.ExcelFile(self.tier1_path) as xls:
            self.xls = xls
            self._validate_sheets()
            self._process_sheets()

    def _validate_sheets(self):
        """Check that the Excel file contains exactly the required sheets and columns.

        Raises
        ------
        ValueError
            If any required sheet is missing, any unexpected sheet is present,
            any required column is absent from a sheet, or any unexpected
            column is present (except in "Tier 1 Celltype Metadata", whose
            column set is study-specific and not validated).
        """
        available_sheets = set(self.xls.sheet_names)
        required_sheets  = set(self.required_columns.keys())

        if available_sheets != required_sheets:
            missing = required_sheets - available_sheets
            extra   = available_sheets - required_sheets
            msg = "The Excel file does not contain the required sheets.\n"
            if missing:
                msg += f"Missing sheets: {', '.join(missing)}\n"
            if extra:
                msg += f"Unexpected sheets: {', '.join(extra)}\n"
            raise ValueError(msg)

        for sheet_name in available_sheets:
            if sheet_name == "Tier 1 Celltype Metadata":
                continue

            sheet_cols    = set(self.xls.parse(sheet_name).columns)
            required_cols = set(self.required_columns[sheet_name])
            missing_cols  = required_cols - sheet_cols
            extra_cols    = sheet_cols - required_cols

            if missing_cols:
                raise ValueError(
                    f"Sheet '{sheet_name}' is missing required columns: "
                    f"{', '.join(missing_cols)}"
                )
            if extra_cols:
                raise ValueError(
                    f"Sheet '{sheet_name}' contains unexpected columns: "
                    f"{', '.join(extra_cols)}"
                )

    def _process_sheets(self):
        """Strip instruction rows and retain only data rows from each sheet.

        Each sheet contains human-readable instructions above a sentinel row
        reading ``"FILL OUT INFORMATION BELOW THIS ROW"``. Everything above
        (and including) that row is discarded so only the actual metadata
        entries remain.

        Raises
        ------
        ValueError
            If the sentinel row is not found in any sheet.
        """
        marker = "FILL OUT INFORMATION BELOW THIS ROW"
        for sheet_name in self.xls.sheet_names:
            sheet_data   = self.xls.parse(sheet_name)
            marker_index = sheet_data[sheet_data.iloc[:, 0] == marker].index
            if marker_index.empty:
                raise ValueError(
                    f'Marker "{marker}" not found in sheet "{sheet_name}".'
                )
            self.tier1_dict[sheet_name] = sheet_data.iloc[marker_index[0] + 1:]

    def get_metadata(self, sheet_name):
        """Return the metadata row(s) matching the current dataset/donor/sample.

        For the dataset, donor, and sample sheets a single matching row is
        returned as a dict. ``donor_id`` is resolved from the sample sheet on
        first call and stored for use by the subsequent donor sheet query.

        The celltype sheet is structured differently — it contains one row per
        barcode rather than one row per entity — so it is returned as a
        DataFrame rather than a dict. Its index is set to a unique barcode
        identifier before returning (see notes below on index construction).

        Parameters
        ----------
        sheet_name : str
            One of the four Tier 1 sheet names.

        Returns
        -------
        dict or pandas.DataFrame or None
            A single-row dict for dataset/donor/sample sheets; a DataFrame
            indexed by barcode for the celltype sheet; ``None`` if the
            celltype sheet has no recognisable barcode column.

        Raises
        ------
        ValueError
            If no matching row is found for the current sample/donor/dataset ID.

        Notes
        -----
        Barcode index construction for the celltype sheet:

        * If ``barcode_sample`` is present, barcodes are not globally unique
          (the same sequence may appear in multiple samples). A composite
          ``{barcode_sample}_{barcode_id}`` index is used to guarantee
          uniqueness across the atlas.
        * If only ``barcode_id`` is present, barcodes are already globally
          unique and used as-is.
        * If neither column is present, ``None`` is returned and celltype
          metadata is skipped.
        """
        metadata_sheet = self.tier1_dict[sheet_name]

        if sheet_name == "Tier 1 Sample Metadata":
            matching_row = metadata_sheet[metadata_sheet["sample_id"] == self.sample_id]
            if matching_row.empty:
                raise ValueError(
                    f'No row found in "{sheet_name}" for sample_id "{self.sample_id}".'
                )
            self.donor_id = matching_row["donor_id"].iloc[0]

        elif sheet_name == "Tier 1 Donor Metadata":
            matching_row = metadata_sheet[metadata_sheet["donor_id"] == self.donor_id]
            if matching_row.empty:
                raise ValueError(
                    f'No row found in "{sheet_name}" for donor_id "{self.donor_id}".'
                )

        elif sheet_name == "Tier 1 Dataset Metadata":
            matching_row = metadata_sheet[metadata_sheet["dataset_id"] == self.dataset_id]
            if matching_row.empty:
                raise ValueError(
                    f'No row found in "{sheet_name}" for dataset_id "{self.dataset_id}".'
                )

        elif sheet_name == "Tier 1 Celltype Metadata":
            if "barcode_sample" in metadata_sheet.columns:
                metadata_sheet["barcode_sample_id"] = (
                    metadata_sheet["barcode_sample"]
                    + "_"
                    + metadata_sheet["barcode_id"].astype(str)
                )
                metadata_sheet.set_index("barcode_sample_id", inplace=True)
            elif "barcode_id" in metadata_sheet.columns:
                metadata_sheet.set_index("barcode_id", inplace=True)
            else:
                return None
            return metadata_sheet

        return matching_row.iloc[0].to_dict()

    def populate_metadata(self):
        """Write Tier 1 metadata into ``adata.obs``.

        Merges donor, sample, and dataset metadata into a single flat dict and
        broadcasts each field as a column in ``adata.obs`` (same value for all
        cells in the sample, as required by the AnnData/HCA convention).

        If a celltype sheet is present, its per-barcode annotations are joined
        to ``adata.obs`` by barcode index. Barcodes present in the sheet but
        absent from ``adata`` are silently dropped; barcodes in ``adata``
        without a celltype entry receive ``"NA"``.

        Raises
        ------
        ValueError
            If any metadata value is a list (AnnData obs columns must be
            scalar).
        """
        metadata_sample   = self.get_metadata("Tier 1 Sample Metadata")
        metadata_donor    = self.get_metadata("Tier 1 Donor Metadata")
        metadata_dataset  = self.get_metadata("Tier 1 Dataset Metadata")
        metadata_celltype = self.get_metadata("Tier 1 Celltype Metadata")

        if metadata_donor and metadata_sample and metadata_dataset:
            metadata_obs = {**metadata_donor, **metadata_sample, **metadata_dataset}

        if any(isinstance(v, list) for v in metadata_obs.values()):
            raise ValueError(
                "One or more metadata values are lists, which is not supported in adata.obs."
            )

        for key, value in metadata_obs.items():
            self.adata.obs[key] = value

        if metadata_celltype is not None and isinstance(metadata_celltype, pd.DataFrame):
            dup_count = metadata_celltype.index.duplicated(keep=False).sum()
            if dup_count > 0:
                print(f"Removed {dup_count} rows with duplicated barcodes from celltype metadata.")
            metadata_celltype = metadata_celltype[~metadata_celltype.index.duplicated(keep=False)]

            # Build a composite barcode index on adata.obs to match the celltype sheet.
            if "barcode_sample" in metadata_celltype.columns:
                self.adata.obs["barcode_sample_id"] = (
                    self.adata.obs["sample_id"] + "_" + self.adata.obs.index.astype(str)
                )
                self.adata.obs.set_index("barcode_sample_id", inplace=True)

            metadata_celltype = metadata_celltype.loc[
                metadata_celltype.index.isin(self.adata.obs.index)
            ]
            for column in metadata_celltype.columns:
                self.adata.obs[column] = metadata_celltype[column].reindex(
                    self.adata.obs.index, fill_value="NA"
                )

            # Ensure barcodes are unique across samples even when barcode_sample
            # is absent from the celltype sheet.
            if "barcode_sample" not in metadata_celltype.columns:
                self.adata.obs["barcode_id"] = (
                    self.sample_id + "_" + self.adata.obs.index.astype(str)
                )
                self.adata.obs.set_index("barcode_id", inplace=True)

        else:
            print("No celltype metadata detected, skipping.")
