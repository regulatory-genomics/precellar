mod bam;
mod fastq;
mod inspect;

use pyo3::prelude::*;

#[pymodule]
pub(crate) fn register_utils(parent_module: &Bound<'_, PyModule>) -> PyResult<()> {
    let utils = PyModule::new(parent_module.py(), "utils")?;

    utils.add_function(wrap_pyfunction!(fastq::trim_fastq, &utils)?)?;
    utils.add_function(wrap_pyfunction!(fastq::strip_barcode_from_fastq, &utils)?)?;
    utils.add_function(wrap_pyfunction!(fastq::extract_barcode_from_name, &utils)?)?;
    utils.add_function(wrap_pyfunction!(fastq::multiplex_fastq, &utils)?)?;
    utils.add_function(wrap_pyfunction!(inspect::inspect_fastq, &utils)?)?;

    utils.add_function(wrap_pyfunction!(bam::bam_to_fastq, &utils)?)?;

    parent_module.add_submodule(&utils)
}
