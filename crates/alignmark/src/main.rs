mod cli;
mod evaluate;
mod output;
mod panel;
mod sam;
mod simulate;
mod site_evaluate;
mod splice_audit;
mod truth_catalog;

use anyhow::Result;
use clap::Parser;
use cli::{Cli, Command};
use evaluate::evaluate;
use panel::build_panel;
use simulate::simulate;

fn main() -> Result<()> {
    let cli = Cli::parse();
    match cli.command {
        Command::BuildPanel(args) => build_panel(args),
        Command::Simulate(args) => simulate(*args),
        Command::Evaluate(args) => evaluate(*args),
        Command::EvaluateSite(args) => site_evaluate::evaluate_site(args),
        Command::AuditSplice(args) => splice_audit::run(args),
    }
}
