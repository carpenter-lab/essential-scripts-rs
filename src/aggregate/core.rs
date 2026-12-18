use crate::io;
use crate::io::WriteToCsvOrStdout;
use anyhow::{Context, Result};
use polars::prelude::*;
use std::path::PathBuf;

pub fn process_input_lazy(df: LazyFrame, keep_alpha: bool) -> LazyFrame {
    let df2 = df
        .group_by(["sample", "barcode", "chain"])
        .agg([
            col("v_gene").alias("v_gene"),
            col("d_gene").alias("d_gene"),
            col("j_gene").alias("j_gene"),
            col("cdr3").alias("cdr3"),
        ])
        .group_by(["sample", "barcode"])
        .agg([
            col("cdr3")
                .filter(col("chain").eq(lit("TRB")))
                .alias("cdr3_TRB")
                .explode(ExplodeOptions {
                    empty_as_null: true,
                    keep_nulls: true,
                }),
            col("v_gene")
                .filter(col("chain").eq(lit("TRB")))
                .alias("v_gene_TRB")
                .explode(ExplodeOptions {
                    empty_as_null: true,
                    keep_nulls: true,
                }),
            col("j_gene")
                .filter(col("chain").eq(lit("TRB")))
                .alias("j_gene_TRB")
                .explode(ExplodeOptions {
                    empty_as_null: true,
                    keep_nulls: true,
                }),
            col("cdr3")
                .filter(col("chain").eq(lit("TRA")))
                .alias("cdr3_TRA")
                .explode(ExplodeOptions {
                    empty_as_null: true,
                    keep_nulls: true,
                }),
            col("v_gene")
                .filter(col("chain").eq(lit("TRA")))
                .alias("v_gene_TRA")
                .explode(ExplodeOptions {
                    empty_as_null: true,
                    keep_nulls: true,
                }),
            col("j_gene")
                .filter(col("chain").eq(lit("TRA")))
                .alias("j_gene_TRA")
                .explode(ExplodeOptions {
                    empty_as_null: true,
                    keep_nulls: true,
                }),
        ])
        .explode(
            col("^.*_TRA$").into_selector().unwrap(),
            ExplodeOptions {
                empty_as_null: true,
                keep_nulls: true,
            },
        )
        .explode(
            col("^.*_TRB$").into_selector().unwrap(),
            ExplodeOptions {
                empty_as_null: true,
                keep_nulls: true,
            },
        )
        .group_by([col("sample"), col("^.*_TRA$"), col("^.*_TRB$")])
        .agg([len().alias("count")])
        .with_column(col("sample").str().replace_all(lit("-"), lit(":"), false));
    if keep_alpha {
        df2.select([
            col("sample"),
            col("cdr3_TRB").alias("CDR3b"),
            col("v_gene_TRB").alias("TRBV"),
            col("j_gene_TRB").alias("TRBJ"),
            col("cdr3_TRA").alias("CDR3a"),
            col("v_gene_TRA").alias("TRAV"),
            col("j_gene_TRA").alias("TRAJ"),
            col("count"),
        ])
    } else {
        df2.select([
            col("sample"),
            col("cdr3_TRB").alias("CDR3b"),
            col("v_gene_TRB").alias("TRBV"),
            col("j_gene_TRB").alias("TRBJ"),
            col("cdr3_TRA").alias("CDR3a"),
            col("count"),
        ])
    }
}

pub(crate) fn aggregate_cellranger_tcr_output(
    input_files: Vec<PathBuf>,
    output_file: PathBuf,
    keep_alpha: bool,
) -> Result<()> {
    let concat_args = UnionArgs {
        parallel: true,
        rechunk: true,
        // Per-file schema inference can disagree, e.g. a column that is blank in
        // every row of a small file is read as String rather than Int64.
        to_supertypes: true,
        diagonal: false,
        strict: false,
        from_partitioned_ds: false,
        maintain_order: true,
    };

    eprintln!("Processing {} files", input_files.len());
    let mut dfs = Vec::new();

    for input_file in input_files {
        let df = io::read_from_file(input_file, None);
        dfs.push(df?.with_streaming(true));
    }

    let concatenated = Context::context(
        concat(&dfs, concat_args),
        "Failed to concatenate input files",
    )?
    .with_streaming(true);
    let processed = process_input_lazy(concatenated, keep_alpha)
        .filter(col("CDR3b").is_not_null())
        .filter(col("CDR3b").neq(lit("")));

    processed.write_to_csv_or_stdout(output_file)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_helpers::write_text_file;
    use polars_testing::assert_dataframe_equal;
    use temp_testdir::TempDir;

    const CONTIG_HEADER: &str =
        "sample,barcode,chain,v_gene,d_gene,j_gene,cdr3,exact_subclonotype_id";

    #[test]
    fn aggregate_files_with_mismatched_column_types() {
        // `exact_subclonotype_id` is inferred as Int64 in the first file and,
        // because it is blank in every row, as String in the second.
        let temp = TempDir::default();
        let int_ids = temp.join("int_ids.csv");
        let blank_ids = temp.join("blank_ids.csv");
        let output = temp.join("output.csv");
        write_text_file(
            &int_ids,
            &format!(
                "{CONTIG_HEADER}\n\
                 S1-Inf,AAA-1,TRB,TRBV7-2,,TRBJ1-4,CASSLGLWEKLFF,1\n\
                 S1-Inf,AAA-1,TRA,TRAV1-2,,TRAJ47,CAVRDGNKLVF,1\n"
            ),
        );
        write_text_file(
            &blank_ids,
            &format!(
                "{CONTIG_HEADER}\n\
                 S2-Inf,BBB-1,TRB,TRBV6-5,,TRBJ1-3,CASRRGNTIYF,\n"
            ),
        );

        aggregate_cellranger_tcr_output(vec![int_ids, blank_ids], output.clone(), false)
            .expect("aggregating files with mismatched column types should succeed");

        let df = io::read_from_file(output, None)
            .unwrap()
            .collect()
            .unwrap()
            .sort(["sample"], Default::default())
            .unwrap();
        let expected = df!(
            "sample" => ["S1:Inf", "S2:Inf"],
            "CDR3b" => ["CASSLGLWEKLFF", "CASRRGNTIYF"],
            "TRBV" => ["TRBV7-2", "TRBV6-5"],
            "TRBJ" => ["TRBJ1-4", "TRBJ1-3"],
            "CDR3a" => [Some("CAVRDGNKLVF"), None],
            "count" => [1i64, 1]
        )
        .unwrap();
        assert_dataframe_equal!(&df, &expected);
    }

    #[test]
    fn test_process_input_lazy() {
        let df = df!(
            "sample" => [
                "U91846-Inf",
                "U91846-Inf",
                "U91846-Inf",
                "U91846-Inf",
                "U91846-Inf",
                "U90979-Peptide",
                "U90979-Peptide",
                "U90979-Peptide",
                "U90979-Peptide",
                "U90979-Peptide",
                "U90979-Peptide"
            ],
            "barcode" => [
                "ACACTGATCCTTGCCA-1",
                "ACACTGATCCTTGCCA-1",
                "AGATCTGGTGCAGACA-1",
                "AGCATACCACACAGAG-1",
                "AGCATACCACACAGAG-1",
                "AAACCTGTCATCGCTC-1",
                "AAACCTGTCATCGCTC-1",
                "AAGGCAGTCGGTGTCG-1",
                "AAGGCAGTCGGTGTCG-1",
                "AAGGCAGTCGGTGTCG-1",
                "AAGGCAGTCGGTGTCG-1"
            ],
            "chain" => ["TRB", "TRA", "TRB", "TRA", "TRB", "TRB", "TRA", "TRB", "TRB", "TRA", "TRA"],
            "v_gene" => [
                "TRBV7-2",
                "TRAV1-2",
                "TRBV6-5",
                "TRAV10",
                "TRBV15",
                "TRBV27",
                "TRAV12-3",
                "TRBV5-4",
                "TRBV20-1",
                "TRAV41",
                "TRAV8-6"
            ],
            "d_gene" => [None, None, None, None, None, Some("TRBD1"), None, None, None, None, None],
            "j_gene" => [
                "TRBJ1-4",
                "TRAJ47",
                "TRBJ1-3",
                "TRAJ36",
                "TRBJ2-1",
                "TRBJ2-7",
                "TRAJ36",
                "TRBJ2-3",
                "TRBJ1-1",
                "TRAJ47",
                "TRAJ56"
            ],
            "cdr3" => [
                "CASSLGLWEKLFF",
                "CAVRDGNKLVF",
                "CASRRGNTIYF",
                "CVVSSQTGANNLFF",
                "CATSRDRGRNNEQFF",
                "CASSLLGQGWDEQYF",
                "CAMSHQTGANNLFF",
                "CASSLMGGASDTQYF",
                "CSALILNAEAFF",
                "CAVNRNKLVF",
                "CAVSGDTGANSKLTF"
            ]
        )
            .unwrap()
            .lazy();

        let df = process_input_lazy(df, false)
            .collect()
            .unwrap()
            .sort(["sample", "CDR3b", "CDR3a"], Default::default())
            .unwrap();

        let df_expected = df!(
            "sample" => [
                "U90979:Peptide",
                "U90979:Peptide",
                "U91846:Inf",
                "U90979:Peptide",
                "U90979:Peptide",
                "U90979:Peptide",
                "U91846:Inf",
                "U91846:Inf"
            ],
            "CDR3b" => [
                "CASSLMGGASDTQYF",
                "CSALILNAEAFF",
                "CASRRGNTIYF",
                "CASSLMGGASDTQYF",
                "CSALILNAEAFF",
                "CASSLLGQGWDEQYF",
                "CASSLGLWEKLFF",
                "CATSRDRGRNNEQFF"
            ],
            "TRBV" => [
                "TRBV5-4",
                "TRBV20-1",
                "TRBV6-5",
                "TRBV5-4",
                "TRBV20-1",
                "TRBV27",
                "TRBV7-2",
                "TRBV15"
            ],
            "TRBJ" => [
                "TRBJ2-3",
                "TRBJ1-1",
                "TRBJ1-3",
                "TRBJ2-3",
                "TRBJ1-1",
                "TRBJ2-7",
                "TRBJ1-4",
                "TRBJ2-1"
            ],
            "CDR3a" => [
                Some("CAVNRNKLVF"),
                Some("CAVSGDTGANSKLTF"),
                None,
                Some("CAVSGDTGANSKLTF"),
                Some("CAVNRNKLVF"),
                Some("CAMSHQTGANNLFF"),
                Some("CAVRDGNKLVF"),
                Some("CVVSSQTGANNLFF")
            ],
            "count" => [1, 1, 1, 1, 1, 1, 1, 1]
        )
        .unwrap()
        .lazy()
        .with_column(col("count").cast(DataType::UInt32))
        .collect()
        .unwrap()
        .sort(["sample", "CDR3b", "CDR3a"], Default::default())
        .unwrap();
        assert_dataframe_equal!(&df, &df_expected);
    }
}
