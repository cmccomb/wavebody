use std::env;
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Write};
use std::process::ExitCode;

use wavebody::wamit::{read_gdf, write_added_mass_limit};
use wavebody::{FrequencyLimit, Point, solve_added_mass};

fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args = env::args_os().skip(1).collect::<Vec<_>>();
    let [geometry, density] = args.as_slice() else {
        return Err("usage: wavebody <geometry.gdf> <fluid-density>".into());
    };
    let density = density.to_str().ok_or("invalid density")?.parse()?;
    let geometry = read_gdf(BufReader::new(File::open(geometry)?))?;
    let zero = solve_added_mass(
        &geometry.triangles,
        FrequencyLimit::Zero,
        density,
        Point::origin(),
    )?;
    let infinite = solve_added_mass(
        &geometry.triangles,
        FrequencyLimit::Infinite,
        density,
        Point::origin(),
    )?;

    let mut output = BufWriter::new(io::stdout().lock());
    write_added_mass_limit(&mut output, &zero, geometry.reference_length)?;
    write_added_mass_limit(&mut output, &infinite, geometry.reference_length)?;
    output.flush()?;
    Ok(())
}

fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("wavebody: {error}");
            ExitCode::FAILURE
        }
    }
}
