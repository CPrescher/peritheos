//! Input errors name the offending argument, value or file.

use peritheos::fit::{
    fit_isothermal_eos, fit_thermal_eos, least_squares, monte_carlo_model_uncertainty,
    propagate_model_uncertainty, FitError, FitErrorKind, IsothermalObservations, MonteCarloOptions,
    SolverOptions, ThermalObservations,
};
use peritheos::isothermal::BM3;
use peritheos::thermal::MieGruneisenDebye;
use peritheos::{load_eosmat, load_eosmat_str, load_eosmat_without_audit, EosmatErrorKind};

fn isothermal_error(
    pressure: &[f64],
    volume: &[f64],
    pressure_sigma: &[f64],
    volume_sigma: Option<&[f64]>,
    initial: &[f64],
) -> String {
    let error = fit_isothermal_eos(
        IsothermalObservations {
            pressure,
            volume,
            pressure_sigma,
            volume_sigma,
            observation_cholesky: None,
        },
        initial,
        &[50.0, 1.0],
        &[300.0, 10.0],
        SolverOptions::default(),
        |parameters| BM3::new(10.0, parameters[0], parameters[1]).map_err(FitError::from),
    )
    .expect_err("the input is invalid");
    assert_eq!(error.kind(), FitErrorKind::InvalidInput);
    error.to_string()
}

#[test]
fn isothermal_fit_errors_name_lengths_and_values() {
    let pressure = [2.2, 7.7, 15.2];
    let volume = [9.8, 9.4, 9.0];
    let sigma = [0.2; 3];
    let initial = [160.0, 4.0];

    let message = isothermal_error(&pressure[..2], &volume, &sigma, None, &initial);
    assert!(message.contains("same non-zero length"), "{message}");
    assert!(
        message.contains("pressure has 2, volume 3, pressure_sigma 3"),
        "{message}"
    );

    let message = isothermal_error(&pressure, &[9.8, -9.4, 9.0], &sigma, None, &initial);
    assert!(message.contains("volume[1] = -9.4"), "{message}");

    let message = isothermal_error(&pressure, &volume, &[0.2, 0.2, 0.0], None, &initial);
    assert!(message.contains("pressure_sigma[2] = 0"), "{message}");

    let message = isothermal_error(&pressure, &volume, &sigma, Some(&[0.01; 2]), &initial);
    assert!(
        message.contains("volume_sigma has 2 values for 3 observations"),
        "{message}"
    );

    let message = isothermal_error(&pressure, &volume, &sigma, None, &[160.0, 12.0]);
    assert!(message.contains("parameter 1"), "{message}");
    assert!(message.contains("initial 12"), "{message}");
    assert!(message.contains("[1, 10]"), "{message}");

    let message = isothermal_error(&pressure, &volume, &sigma, None, &[160.0]);
    assert!(
        message.contains("initial has 1, lower 2, upper 2"),
        "{message}"
    );
}

#[test]
fn thermal_fit_errors_name_the_temperature() {
    let error = fit_thermal_eos(
        ThermalObservations {
            pressure: &[1.0, 2.0],
            volume: &[1.0, 0.99],
            temperature: &[300.0, 0.0],
            pressure_sigma: &[0.1; 2],
            volume_sigma: None,
            temperature_sigma: None,
            observation_cholesky: None,
        },
        &[1.5],
        &[0.5],
        &[3.0],
        SolverOptions::default(),
        |parameters| {
            MieGruneisenDebye::new(
                BM3::new(1.02, 165.0, 5.0)?,
                300.0,
                170.0,
                parameters[0],
                1.0,
                1.0,
            )
            .map_err(FitError::from)
        },
    )
    .expect_err("a zero temperature is invalid");
    let message = error.to_string();
    assert!(
        message.contains("one positive finite value per observation"),
        "{message}"
    );
    assert!(message.contains("temperature[1] = 0"), "{message}");
}

#[test]
fn solver_and_propagation_errors_name_the_argument() {
    let message = least_squares(
        &[1.0, 2.0],
        &[0.0],
        &[3.0, 3.0],
        SolverOptions::default(),
        |parameters| Ok(parameters.to_vec()),
    )
    .expect_err("bounds have another length")
    .to_string();
    assert!(
        message.contains("initial has 2, lower 1, upper 2"),
        "{message}"
    );

    let evaluate = |parameters: &[f64]| Ok(vec![parameters[0]]);
    let message = propagate_model_uncertainty(&[1.0, 2.0], &[1.0], &[0.0], 1.0e-5, false, evaluate)
        .expect_err("covariance has another shape")
        .to_string();
    assert!(
        message.contains("parameter_covariance has 1 values, expected 2 x 2"),
        "{message}"
    );
    let message = propagate_model_uncertainty(&[1.0], &[1.0], &[0.0], 0.0, false, evaluate)
        .expect_err("the step is not positive")
        .to_string();
    assert!(message.contains("relative_step = 0"), "{message}");
    let message = propagate_model_uncertainty(&[1.0], &[1.0], &[], 1.0e-5, false, evaluate)
        .expect_err("state variance has another length")
        .to_string();
    assert!(
        message.contains("a state variance of 1; got 1, 1 and 0"),
        "{message}"
    );

    let sample = |parameters: &[f64], _: &[f64]| Ok(vec![parameters[0]]);
    let cases = [
        (
            MonteCarloOptions {
                sample_count: 1,
                ..Default::default()
            },
            vec![],
            "sample_count = 1",
        ),
        (
            MonteCarloOptions {
                confidence: 1.5,
                ..Default::default()
            },
            vec![],
            "confidence = 1.5",
        ),
        (
            MonteCarloOptions {
                max_attempts: 10,
                ..Default::default()
            },
            vec![],
            "max_attempts = 10",
        ),
        (
            MonteCarloOptions::default(),
            vec![-0.5],
            "state_sigmas[0] = -0.5",
        ),
    ];
    for (options, state_sigmas, expected) in cases {
        let state_means = vec![1.0; state_sigmas.len()];
        let message = monte_carlo_model_uncertainty(
            &[1.0],
            &[1.0],
            &state_means,
            &state_sigmas,
            options,
            sample,
        )
        .expect_err("the options or states are invalid")
        .to_string();
        assert!(message.contains(expected), "{message}");
    }
}

#[test]
fn eosmat_errors_name_the_file_and_the_stated_format() {
    let path = std::path::Path::new("no-such-directory").join("missing.eosmat");
    for error in [
        load_eosmat(&path).expect_err("the file is missing"),
        load_eosmat_without_audit(&path).expect_err("the file is missing"),
    ] {
        assert_eq!(error.kind(), EosmatErrorKind::Io);
        let peritheos::EosmatError::Io(source) = &error else {
            panic!("expected an I/O error, got {error:?}");
        };
        assert_eq!(source.kind(), std::io::ErrorKind::NotFound);
        assert!(error.to_string().contains("missing.eosmat"), "{error}");
    }

    let error = load_eosmat_str(r#"{"format": "other.format", "format_version": 7}"#)
        .expect_err("the format is unsupported");
    assert_eq!(error.kind(), EosmatErrorKind::InvalidDocument);
    let message = error.to_string();
    assert!(message.contains("supported formats are"), "{message}");
    assert!(
        message.contains(r#"found format "other.format" and format_version 7"#),
        "{message}"
    );

    let message = load_eosmat_str(r#"{"eos_records": []}"#)
        .expect_err("the version is missing")
        .to_string();
    assert!(
        message.contains("found format absent and format_version absent"),
        "{message}"
    );

    let message = load_eosmat_str(r#"{"format": "peritheos.material", "format_version": 5}"#)
        .expect_err("a v5 document has no format key")
        .to_string();
    assert!(
        message.contains("EOSMAT v5 uses format_version alone; remove format"),
        "{message}"
    );
}
