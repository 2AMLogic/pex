use pex::benchmarks::{suite, BenchmarkReport, Tolerance};
use pex::verify::{capacitance, conductance, lumped_charge};

#[test]
fn canonical_references_and_json_report() {
    let cases = suite().unwrap();
    let mut report = BenchmarkReport::default();
    let expected = [
        ("rectangular-bar", 1),
        ("right-angle-bend", 1),
        ("kelvin-via-chain", 1),
        ("slotted-strap", 1),
        ("parallel-plates", 2),
        ("single-microstrip", 1),
        ("coupled-strips", 2),
        ("orthogonal-traces", 1),
        ("distributed-rc-line", 1),
    ];
    assert_eq!(cases.len(), expected.len());
    for (id, count) in expected {
        let case = cases.iter().find(|c| c.id == id).unwrap();
        assert!(!case.source.is_empty() && !case.geometry.is_empty() && !case.terminals.is_empty());
        let rows = case.evaluate().unwrap();
        assert_eq!(rows.len(), count, "{id}");
        for row in &rows {
            assert!(row.passed, "{row:?}");
            assert_eq!(row.case_id, id);
            assert!(!row.unit.is_empty());
        }
        report.measurements.extend(rows);
    }
    let json = serde_json::to_string(&report).unwrap();
    assert_eq!(
        serde_json::from_str::<BenchmarkReport>(&json).unwrap(),
        report
    );
}

#[test]
fn downstream_results_use_the_declared_band() {
    let mut cases = suite().unwrap();
    let bar = cases
        .iter_mut()
        .find(|c| c.id == "rectangular-bar")
        .unwrap();
    let expected = &mut bar.expected[0];
    expected.value = 8.0;
    for tolerance in [Tolerance::Relative(0.125), Tolerance::Absolute(1.0)] {
        expected.tolerance = tolerance;
        assert!(expected.compare(&bar.id, 9.0).unwrap().passed);
        assert!(!expected.compare(&bar.id, 6.9).unwrap().passed);
        assert!(expected.compare(&bar.id, f64::NAN).is_err());
    }
    assert!(!bar.evaluate().unwrap()[0].passed);
}

#[test]
fn full_conductance_accepts_disconnected_passive_networks() {
    let valid = [vec![2., -2., 0.], vec![-2., 2., 0.], vec![0.; 3]];
    assert!(conductance(&valid, 0.).is_ok());
    assert!(conductance(&[vec![1., -1.], vec![-2., 2.]], 0.).is_err()); // asymmetric
    assert!(conductance(&[vec![-1., 1.], vec![1., -1.]], 0.).is_err()); // negative branch
    assert!(conductance(&[vec![3., -2.], vec![-2., 3.]], 0.).is_err()); // ground leak
                                                                        // Each entry and row sum passes its sign/sum tolerance, yet the
                                                                        // differential-mode eigenvalue is -1.5 times the tolerance.
    assert!(conductance(&[vec![-0.75, 0.75], vec![0.75, -0.75]], 1.).is_err());
}

#[test]
fn maxwell_branches_obey_spice_signs() {
    let valid = [vec![3e-15, -2e-15], vec![-2e-15, 2e-15]];
    assert!(capacitance(&valid, 1e-25).is_ok());
    assert!(capacitance(&[vec![2., -1.], vec![0., 2.]], 0.).is_err());
    assert!(capacitance(&[vec![2., 1.], vec![1., 2.]], 0.).is_err());
    assert!(capacitance(&[vec![1., -2.], vec![-2., 3.]], 0.).is_err());
    assert!(capacitance(&[vec![1., 0.], vec![]], 0.).is_err());
    assert!(capacitance(&[vec![f64::NAN]], 0.).is_err());
}

#[test]
fn lumping_compares_charge_at_each_group() {
    let original = [vec![5., -1., -2.], vec![-1., 4., -1.], vec![-2., -1., 6.]];
    let groups = [1, 0, 1];
    let correct = [vec![4., -2.], vec![-2., 7.]];
    let wrong_mutual = [vec![3., -1.], vec![-1., 6.]];
    let leak = [vec![4., -2.], vec![-2., 6.]];
    for voltages in [[1., 1.], [2., -0.5]] {
        assert!(lumped_charge(&original, &correct, &groups, &voltages, 0.).is_ok());
    }
    assert!(lumped_charge(&original, &leak, &groups, &[1., 1.], 0.).is_err());
    assert!(lumped_charge(&original, &wrong_mutual, &groups, &[1., 1.], 0.).is_ok());
    assert!(lumped_charge(&original, &wrong_mutual, &groups, &[2., -0.5], 0.).is_err());
    assert!(lumped_charge(&original, &correct, &[1, 0, 2], &[1., 1.], 0.).is_err());
}
