use pyo3::{prelude::*, types::PyDict};
use std::{path::PathBuf, sync::Arc};

/// Immutable native barcode-to-coordinate index and output grid.
#[pyclass(frozen, module = "precellar.spatial")]
pub(crate) struct SpatialLayout(pub(crate) Arc<precellar::spatial::SpatialLayout>);

#[pymethods]
impl SpatialLayout {
    /// Load a Stereo-seq CID25 chip mask. bin_size is in native grid units.
    ///
    /// Supports bpMatrix_1 [height,width,1], exact CID lookup and mask-local
    /// coordinates only. No image registration or mismatch rescue is performed.
    #[staticmethod]
    #[pyo3(signature = (mask, *, bin_size=1))]
    fn stereo_seq(py: Python<'_>, mask: PathBuf, bin_size: u32) -> anyhow::Result<Self> {
        py.detach(move || precellar::spatial::SpatialLayout::stereo_seq(mask, bin_size))
            .map(|layout| Self(Arc::new(layout)))
    }

    #[getter]
    fn bin_size(&self) -> u32 {
        self.0.bin_size
    }

    #[getter]
    fn pitch_nm(&self) -> u32 {
        self.0.pitch_nm
    }
}

pub(crate) fn register_spatial(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let module = PyModule::new(parent.py(), "spatial")?;
    module.add_class::<SpatialLayout>()?;
    parent.add_submodule(&module)?;
    PyModule::import(parent.py(), "sys")?
        .getattr("modules")?
        .cast_into::<PyDict>()?
        .set_item("precellar.spatial", &module)?;
    Ok(())
}
