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

    // the table as an AnnData, so the scRNA-seq components can process it
    | extract_table.run(
      fromState: ["input": "input"],
      toState: ["table": "output"]
    )

    | log_cp.run(
      fromState: ["input": "table"],
      args: [normalization_id: "log_cp10k", n_cp: 10000],
      toState: ["normalized": "output"]
    )

    | hvg.run(
      fromState: ["input": "normalized"],
      toState: ["hvg": "output"]
    )

    | pca.run(
      fromState: ["input": "hvg"],
      toState: ["pca": "output"]
    )

    | knn.run(
      fromState: ["input": "pca"],
      toState: ["knn": "output"]
    )

    // put the processed table back, the other elements are copied as they are
    | replace_table.run(
      fromState: [
        "input_raw": "input",
        "input_table": "knn"
      ],
      toState: ["output_dataset": "output"]
    )

    // fail before publishing anything that does not match the common spatial format
    | validate_dataset.run(
      fromState: ["input_spatial_dataset": "output_dataset"],
      toState: { id, output, state -> state }
    )

    | setState(["output_dataset"])

  emit:
  output_ch
}
