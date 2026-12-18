use clap::CommandFactory;
use clap::{Parser, Subcommand};
use polars::prelude::PolarsError;
mod docs;

use essential_scripts_rs::{
    aggregate, copy_cellranger_outs, dryad, enrich, geo_submission, plate_reader, split, tcr_align,
    tcr_cluster, tcrmatch, underlying_clap_error_kind,
};

#[derive(Parser)]
#[command(version, about, long_about = None, arg_required_else_help = true)]
struct Cli {
    #[command(subcommand)]
    command: Option<Commands>,

    #[arg(long, hide = true)]
    markdown_help: bool,
}

#[derive(Subcommand)]
enum Commands {
    #[command(flatten)]
    Aggregate(aggregate::Commands),

    #[command(flatten)]
    Split(split::Commands),

    #[command(flatten)]
    ReformatPlateReaderData(plate_reader::Commands),

    #[command(flatten)]
    CopyCellRangerOuts(copy_cellranger_outs::Commands),

    #[command(flatten)]
    TcrAlign(tcr_align::Commands),

    #[command(flatten)]
    MatchFastq(geo_submission::Commands),

    #[command(flatten)]
    RunEnrichr(enrich::Commands),

    #[command(flatten)]
    Dryad(dryad::Commands),

    #[command(flatten)]
    Gliph(tcr_cluster::Commands),

    #[command(flatten)]
    TcrMatch(tcrmatch::Commands),
}

pub(crate) fn main_helper(cli: Cli) {
    let result = match cli.command {
        Some(Commands::Aggregate(cmd)) => aggregate::handle_command(cmd),
        Some(Commands::Split(cmd)) => split::handle_command(cmd),
        Some(Commands::ReformatPlateReaderData(cmd)) => plate_reader::handle_command(cmd),
        Some(Commands::CopyCellRangerOuts(cmd)) => copy_cellranger_outs::handle_command(cmd),
        Some(Commands::TcrAlign(cmd)) => tcr_align::handle_command(cmd),
        Some(Commands::MatchFastq(cmd)) => geo_submission::handle_command(&cmd),
        Some(Commands::RunEnrichr(cmd)) => enrich::handle_command(cmd),
        Some(Commands::Dryad(cmd)) => dryad::handle_command(cmd),
        Some(Commands::Gliph(cmd)) => tcr_cluster::handle_command(cmd),
        Some(Commands::TcrMatch(cmd)) => tcrmatch::handle_command(cmd),
        None => Ok(()),
    };
    if let Err(err) = result {
        match underlying_clap_error_kind(&err) {
            Some(clap::error::ErrorKind::MissingSubcommand) => {
                let mut c = Cli::command();
                c.error(
                    clap::error::ErrorKind::MissingSubcommand,
                    err.to_string().replace("error: ", ""),
                )
                .exit();
            }
            _ => {
                eprintln!("{}", format_error(&err));
                std::process::exit(1)
            }
        }
    }
}

/// Formats an error chain as `context: context: root cause`.
///
/// Polars wraps an error once per lazy plan node, and each layer repeats the
/// whole inner message, so the chain stops at the first `PolarsError`: it is
/// reduced to its innermost error, without the plan dump polars appends.
fn format_error(err: &anyhow::Error) -> String {
    let mut parts = Vec::new();
    for cause in err.chain() {
        if let Some(polars_err) = cause.downcast_ref::<PolarsError>() {
            parts.push(concise_polars_error(polars_err));
            break;
        }
        parts.push(cause.to_string());
    }
    parts.join(": ")
}

fn concise_polars_error(err: &PolarsError) -> String {
    let mut inner = err;
    while let PolarsError::Context { error, .. } | PolarsError::ExprContext { error, .. } = inner {
        inner = error.as_ref();
    }
    let msg = inner.to_string();
    msg.split("\n\nResolved plan until failure")
        .next()
        .unwrap_or(&msg)
        .trim_end()
        .to_string()
}

fn main() {
    let args = Cli::try_parse().unwrap_or_else(|error| error.exit());

    if args.markdown_help {
        match docs::write_docs_to_file::<Cli>("docs/cli.md") {
            Ok(()) => {
                println!("Markdown help written to docs/cli.md");
                std::process::exit(0);
            }
            Err(err) => {
                eprintln!("Failed to write markdown help: {err}");
                std::process::exit(1);
            }
        }
    }

    main_helper(args);
}

#[cfg(test)]
mod tests {
    use super::*;
    use clap::Parser;
    use pretty_assertions::assert_eq;

    #[test]
    fn parses_no_command() {
        let cli = Cli::try_parse_from(["essential-scripts-rs"]);
        assert_eq!(
            cli.err().unwrap().kind(),
            clap::error::ErrorKind::DisplayHelpOnMissingArgumentOrSubcommand,
        );
    }

    #[test]
    fn format_error_keeps_plain_context_chain() {
        let err = anyhow::anyhow!("root cause")
            .context("middle")
            .context("outer");
        assert_eq!(format_error(&err), "outer: middle: root cause");
    }

    #[test]
    fn format_error_collapses_polars_contexts_and_plan_dump() {
        let polars_err = PolarsError::SchemaMismatch("schemas differ".into())
            .wrap_msg(|msg| {
                format!(
                    "{msg}\n\nResolved plan until failure:\n\n\t---> FAILED HERE <---\nCsv SCAN"
                )
            })
            .context("'filter'".into())
            .context("'group_by'".into());
        let err = anyhow::Error::new(polars_err)
            .context("Failed to collect lazy frame prior to writing to stdout");

        assert_eq!(
            format_error(&err),
            "Failed to collect lazy frame prior to writing to stdout: schemas differ"
        );
    }

    #[test]
    fn rejects_unknown_command() {
        if let Err(err) = Cli::try_parse_from(["essential-scripts-rs", "does-not-exist"]) {
            assert_eq!(err.kind(), clap::error::ErrorKind::InvalidSubcommand);
        } else {
            panic!("expected error")
        }
    }
}
