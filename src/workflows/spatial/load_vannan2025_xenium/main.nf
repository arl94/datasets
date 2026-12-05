workflow auto {
  findStates(params, meta.config)
    | meta.workflow.run(
      auto: [publish: "state"]
    )
}

workflow run_wf {
  take:
  input_ch

  main:
  output_ch = input_ch

    // get the cell types of the sample
    | vannan2025_annotations.run(
      fromState: [
        "input": "input_rds",
        "sample": "sample"
      ],
      toState: ["annotations": "output"]
    )

    // load the xenium output with those cell types, crop if so desired, and validate
    | load_tenx_xenium.run(
      fromState: [
        "id": "id",
        "input": "input",
        "input_annotations": "annotations",
        "cell_type_source_description": "cell_type_source_description",
        "image_source_description": "image_source_description",
        "transcripts_source_description": "transcripts_source_description",
        "nucleus_segmentation_source_description": "nucleus_segmentation_source_description",
        "cell_segmentation_source_description": "cell_segmentation_source_description",
        "transcript_assignment_source_description": "transcript_assignment_source_description",
        "counts_source_description": "counts_source_description",
        "dataset_name": "dataset_name",
        "dataset_url": "dataset_url",
        "dataset_reference": "dataset_reference",
        "dataset_summary": "dataset_summary",
        "dataset_description": "dataset_description",
        "organism": "organism",
        "organism_ontology_term_id": "organism_ontology_term_id",
        "assay": "assay",
        "assay_ontology_term_id": "assay_ontology_term_id",
        "tissue": "tissue",
        "tissue_ontology_term_id": "tissue_ontology_term_id",
        "do_crop": "do_crop",
        "crop_min_x": "crop_min_x",
        "crop_max_x": "crop_max_x",
        "crop_min_y": "crop_min_y",
        "crop_max_y": "crop_max_y"
      ],
      args: [
        cell_type_column: "cell_type",
        obs_columns: ["cell_type_lineage"]
      ],
      toState: ["output_raw": "output_raw"]
    )

    | setState(["output_raw"])

  emit:
  output_ch
}
