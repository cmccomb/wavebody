use std::fs::File;
use std::io::{self, BufReader, BufWriter, Write};

use wavebody::wamit::{read_gdf, write_added_mass_limit, write_radiation};
use wavebody::{FrequencyLimit, FrequencySweep, Point, solve_added_mass, solve_frequency};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    let mut args = args.as_slice();
    let mut tabulated = false;
    let mut lid = None;
    loop {
        match args {
            [option, rest @ ..] if option == "--tabulated" && !tabulated => {
                tabulated = true;
                args = rest;
            }
            [option, path, rest @ ..] if option == "--lid" && lid.is_none() => {
                lid = Some(path);
                args = rest;
            }
            _ => break,
        }
    }
    let [format, mesh, density, heading, frequencies @ ..] = args else {
        return Err(
            "usage: frequency_sweep [--tabulated] [--lid <lid.gdf>] <csv|wamit> <geometry.gdf> <density> <heading-deg> <omega>…"
                .into(),
        );
    };
    if frequencies.is_empty() || (format != "csv" && format != "wamit") {
        return Err("select csv or wamit and provide at least one angular frequency".into());
    }
    if lid.is_some() && format != "csv" {
        return Err("--lid requires csv output".into());
    }
    let geometry = read_gdf(BufReader::new(File::open(mesh)?))?;
    let lid = lid
        .map(|path| read_gdf(BufReader::new(File::open(path)?)))
        .transpose()?;
    let density = density.parse::<f64>()?;
    let heading = heading.parse::<f64>()?.to_radians();
    let frequencies = frequencies
        .iter()
        .map(|x| x.parse::<f64>())
        .collect::<Result<Vec<_>, _>>()?;
    let mut output = BufWriter::new(io::stdout().lock());
    if format == "wamit" {
        for limit in [FrequencyLimit::Zero, FrequencyLimit::Infinite] {
            let result = solve_added_mass(&geometry.triangles, limit, density, Point::origin())?;
            write_added_mass_limit(&mut output, &result, geometry.reference_length)?;
        }
    } else {
        writeln!(
            output,
            "omega,force_mode,motion_mode,added_mass,radiation_damping,excitation_re,excitation_im"
        )?;
    }

    let wave_heading = (format == "csv").then_some(heading);
    let sweep = (lid.is_some() || tabulated || frequencies.len() > 1)
        .then(|| {
            FrequencySweep::with_lid(
                &geometry.triangles,
                lid.as_ref().map_or(&[], |geometry| &geometry.triangles),
                density,
                geometry.gravity,
                Point::origin(),
            )
        })
        .transpose()?;
    for omega in frequencies {
        let result = match &sweep {
            Some(sweep) if tabulated => sweep.solve_tabulated(omega, wave_heading),
            Some(sweep) => sweep.solve(omega, wave_heading),
            None => solve_frequency(
                &geometry.triangles,
                omega,
                density,
                geometry.gravity,
                Point::origin(),
                wave_heading,
            ),
        }?;
        if let Some(excitation) = result.excitation() {
            for (i, force) in excitation.iter().enumerate() {
                for j in 0..6 {
                    let mass = result.added_mass()[i][j];
                    let damping = result.radiation_damping()[i][j];
                    writeln!(
                        output,
                        "{omega},{i},{j},{mass:.16e},{damping:.16e},{:.16e},{:.16e}",
                        force.re, force.im
                    )?;
                }
            }
        } else {
            write_radiation(&mut output, &result, geometry.reference_length)?;
        }
        output.flush()?;
    }
    Ok(())
}
