use precellar_core::hic::{run_with_check, HicRunConfig};
use pyo3::{
    exceptions::{PyRuntimeError, PyValueError},
    prelude::*,
};

#[pyfunction]
fn run_json(py: Python<'_>, config: &str) -> PyResult<String> {
    let config: HicRunConfig =
        serde_json::from_str(config).map_err(|e| PyValueError::new_err(e.to_string()))?;
    config
        .validate()
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    let report = py
        .detach(|| {
            run_with_check(config, &mut || {
                Python::attach(|py| py.check_signals().map_err(anyhow::Error::from))
            })
        })
        .map_err(|e| match e.downcast::<PyErr>() {
            Ok(interrupt) => interrupt,
            Err(error) => PyRuntimeError::new_err(format!("{error:#}")),
        })?;
    py.check_signals()?;
    serde_json::to_string(&report).map_err(|e| PyRuntimeError::new_err(e.to_string()))
}

#[pymodule]
fn precellar_hic(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_function(wrap_pyfunction!(run_json, module)?)?;
    Ok(())
}
