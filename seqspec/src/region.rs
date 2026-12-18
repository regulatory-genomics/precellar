use crate::read::UrlType;
use crate::Modality;

use anyhow::Result;
use file_download::download::Downloader;
use indexmap::{IndexMap, IndexSet};
use itertools::Itertools;
use serde::{Deserialize, Serialize};
use std::{
    collections::HashMap,
    io::BufRead,
    ops::Deref,
    path::{Path, PathBuf},
    sync::{Arc, RwLock},
};

#[derive(Debug, Clone)]
pub struct LibSpec {
    modalities: IndexMap<Modality, Arc<RwLock<Region>>>,
    parent_map: HashMap<String, Arc<RwLock<Region>>>,
    region_map: HashMap<String, Arc<RwLock<Region>>>,
}

impl PartialEq for LibSpec {
    fn eq(&self, other: &Self) -> bool {
        self.modalities.keys().all(|k| {
            self.modalities.get(k).unwrap().read().unwrap().deref()
                == other.modalities.get(k).unwrap().read().unwrap().deref()
        })
    }
}

impl Serialize for LibSpec {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        self.modalities
            .values()
            .collect::<Vec<_>>()
            .serialize(serializer)
    }
}

impl<'de> Deserialize<'de> for LibSpec {
    fn deserialize<D: serde::Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        let regions = Vec::<Region>::deserialize(deserializer)?;
        LibSpec::new(regions).map_err(serde::de::Error::custom)
    }
}

impl LibSpec {
    /// Create a new library specification from top-level regions. The only allowed
    /// region types are modality types.
    pub fn new<I: IntoIterator<Item = Region>>(regions: I) -> Result<Self> {
        let mut modalities = IndexMap::new();
        let mut region_map = HashMap::new();
        let mut parent_map = HashMap::new();
        for region in regions {
            if let RegionType::Modality(modality) = region.region_type {
                let region = Arc::new(RwLock::new(region));
                let region_id = region.read().unwrap().region_id.clone();
                if modalities.insert(modality, region.clone()).is_some() {
                    return Err(anyhow::anyhow!("Duplicate modality: {:?}", modality));
                }
                if region_map
                    .insert(region_id.clone(), region.clone())
                    .is_some()
                {
                    return Err(anyhow::anyhow!("Duplicate region id: {}", region_id));
                }
                for subregion in region.read().unwrap().subregions.iter() {
                    let id = subregion.read().unwrap().region_id.clone();
                    if region_map.insert(id.clone(), subregion.clone()).is_some() {
                        return Err(anyhow::anyhow!("Duplicate region id: {}", id));
                    }
                    parent_map.insert(id, region.clone());
                }
            } else {
                return Err(anyhow::anyhow!("Top-level regions must be modalities"));
            };
        }
        Ok(Self {
            modalities,
            region_map,
            parent_map,
        })
    }

    /// Iterate over all regions with modality type in the library.
    pub fn modalities(&self) -> impl Iterator<Item = &Arc<RwLock<Region>>> {
        self.modalities.values()
    }

    /// Iterate over all regions in the library.
    pub fn regions(&self) -> impl Iterator<Item = &Arc<RwLock<Region>>> {
        self.region_map.values()
    }

    pub fn get_modality(&self, modality: &Modality) -> Option<&Arc<RwLock<Region>>> {
        self.modalities.get(modality)
    }

    pub fn get(&self, region_id: &str) -> Option<&Arc<RwLock<Region>>> {
        self.region_map.get(region_id)
    }

    pub fn get_parent(&self, region_id: &str) -> Option<&Arc<RwLock<Region>>> {
        self.parent_map.get(region_id)
    }

    pub fn cat_barcodes(&self, modality: &Modality) -> Option<Vec<Vec<u8>>> {
        let region = self.get_modality(modality)?;
        region
            .read()
            .unwrap()
            .subregions
            .iter()
            .filter_map(|r| {
                let r = r.read().unwrap();
                if r.region_type.is_barcode() && r.onlist.is_some() {
                    Some(
                        r.onlist
                            .as_ref()
                            .unwrap()
                            .read()
                            .unwrap()
                            .into_iter()
                            .collect::<Vec<_>>(),
                    )
                } else {
                    None
                }
            })
            .reduce(|a, b| {
                a.into_iter()
                    .cartesian_product(b)
                    .map(|(mut a, b)| {
                        a.extend(b);
                        a
                    })
                    .collect()
            })
    }

    /// Returns the maximum nesting depth across all modalities
    pub fn get_max_nesting_depth(&self) -> usize {
        self.modalities()
            .map(|region| region.read().unwrap().get_nesting_depth())
            .max()
            .unwrap_or(0)
    }

    /// Remove a region from the library specification by its ID.
    pub fn delete_region(&self, region_id: &str) -> Result<Self> {
        LibSpec::new(
            self.modalities()
                .filter(|r| r.read().unwrap().region_id != region_id)
                .map(|r| {
                    r.read()
                        .unwrap()
                        .filter_subregions(&|subregion| subregion.region_id != region_id)
                }),
        )
    }
}

pub type RegionId = String;

#[derive(Deserialize, Serialize, Debug, Clone)]
pub struct Region {
    pub region_id: RegionId,
    pub region_type: RegionType,
    pub name: String,
    pub sequence_type: SequenceType,
    pub sequence: String,
    pub min_len: u32,
    pub max_len: u32,
    pub onlist: Option<Onlist>,
    #[serde(rename = "regions", deserialize_with = "deserialize_regions")]
    pub subregions: Vec<Arc<RwLock<Region>>>,
}

impl PartialEq for Region {
    fn eq(&self, other: &Self) -> bool {
        self.region_id == other.region_id
            && self.region_type == other.region_type
            && self.name == other.name
            && self.sequence_type == other.sequence_type
            && self.sequence == other.sequence
            && self.min_len == other.min_len
            && self.max_len == other.max_len
            && self.onlist == other.onlist
            && self
                .subregions
                .iter()
                .zip(other.subregions.iter())
                .all(|(a, b)| a.read().unwrap().deref() == b.read().unwrap().deref())
    }
}

impl Region {
    pub fn is_fixed_length(&self) -> bool {
        self.min_len == self.max_len
    }

    pub fn len(&self) -> Option<u32> {
        if self.min_len == self.max_len {
            Some(self.min_len)
        } else {
            None
        }
    }

    // https://rust-lang.github.io/rust-clippy/master/index.html#len_without_is_empty
    // It is good custom to have both methods, because for some data structures, asking about the length will be a costly operation, whereas .is_empty() can usually answer in constant time. Also it used to lead to false positives on the len_zero lint – currently that lint will ignore such entities.
    pub fn is_empty(&self) -> bool {
        self.min_len != self.max_len
    }

    /// Returns the maximum nesting depth of this region
    pub fn get_nesting_depth(&self) -> usize {
        let mut max_depth = 0;
        if !self.subregions.is_empty() {
            // Add 1 for current level and recursively check subregions
            max_depth = 1 + self
                .subregions
                .iter()
                .map(|subregion| subregion.read().unwrap().get_nesting_depth())
                .max()
                .unwrap_or(0);
        }
        max_depth
    }

    pub fn filter_subregions<F>(&self, predicate: &F) -> Self
    where
        F: Fn(&Region) -> bool,
    {
        let subregions = self
            .subregions
            .iter()
            .filter_map(|r| {
                let r = r.read().unwrap();
                if predicate(&r) {
                    Some(Arc::new(RwLock::new(r.filter_subregions(predicate))))
                } else {
                    None
                }
            })
            .collect();
        Self {
            region_id: self.region_id.clone(),
            region_type: self.region_type,
            name: self.name.clone(),
            sequence_type: self.sequence_type,
            sequence: self.sequence.clone(),
            min_len: self.min_len,
            max_len: self.max_len,
            onlist: self.onlist.clone(),
            subregions,
        }
    }
}

fn deserialize_regions<'de, D>(deserializer: D) -> Result<Vec<Arc<RwLock<Region>>>, D::Error>
where
    D: serde::Deserializer<'de>,
{
    if let Some(regions) = Option::<Vec<Region>>::deserialize(deserializer)? {
        Ok(regions
            .into_iter()
            .map(|x| Arc::new(RwLock::new(x)))
            .collect())
    } else {
        Ok(Vec::new())
    }
}
#[derive(Debug, Copy, Clone, PartialEq, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum RegionType {
    Barcode,
    Cdna,
    #[serde(rename = "custom_primer")]
    CustomPrimer,
    Fastq,
    FastqLink,
    Gdna,
    Hic,
    #[serde(rename = "illumina_p5")]
    IlluminaP5,
    #[serde(rename = "illumina_p7")]
    IlluminaP7,
    Index5,
    Index7,
    Linker,
    Me1,
    Me2,
    Methyl,
    Named,
    #[serde(rename = "nextera_read1")]
    NexteraRead1,
    #[serde(rename = "nextera_read2")]
    NexteraRead2,
    #[serde(rename = "poly_a")]
    PolyA,
    #[serde(rename = "poly_g")]
    PolyG,
    #[serde(rename = "poly_t")]
    PolyT,
    #[serde(rename = "poly_c")]
    PolyC,
    S5,
    S7,
    #[serde(rename = "truseq_read1")]
    TruseqRead1,
    #[serde(rename = "truseq_read2")]
    TruseqRead2,
    Umi,
    #[serde(untagged)]
    Modality(Modality),
}

impl core::fmt::Display for RegionType {
    fn fmt(&self, f: &mut core::fmt::Formatter) -> core::fmt::Result {
        if self.is_barcode() {
            write!(f, "B")
        } else if self.is_umi() {
            write!(f, "U")
        } else if self.is_sequencing_primer() {
            write!(f, "P")
        } else if self.is_target() {
            write!(f, "T")
        } else {
            write!(f, "O")
        }
    }
}

impl RegionType {
    pub fn is_modality(&self) -> bool {
        matches!(self, RegionType::Modality(_))
    }

    pub fn is_barcode(&self) -> bool {
        matches!(self, RegionType::Barcode)
    }

    pub fn is_umi(&self) -> bool {
        matches!(self, RegionType::Umi)
    }

    /// Check if the region contains region of interest (insertion).
    pub fn is_target(&self) -> bool {
        matches!(self, RegionType::Gdna | RegionType::Cdna)
    }

    pub fn is_poly_nucl(&self) -> Option<u8> {
        match self {
            RegionType::PolyA => Some(b'A'),
            RegionType::PolyG => Some(b'G'),
            RegionType::PolyT => Some(b'T'),
            RegionType::PolyC => Some(b'C'),
            _ => None,
        }
    }

    pub fn is_sequencing_primer(&self) -> bool {
        matches!(
            self,
            RegionType::CustomPrimer
                | RegionType::TruseqRead1
                | RegionType::TruseqRead2
                | RegionType::NexteraRead1
                | RegionType::NexteraRead2
                | RegionType::IlluminaP5
                | RegionType::IlluminaP7
        )
    }

    pub fn from_str_case_insensitive(s: &str) -> Option<Self> {
        match s.to_lowercase().as_str() {
            "barcode" => Some(RegionType::Barcode),
            "cdna" => Some(RegionType::Cdna),
            "custom_primer" | "customprime" => Some(RegionType::CustomPrimer),
            "fastq" => Some(RegionType::Fastq),
            "fastq_link" | "fastqlink" => Some(RegionType::FastqLink),
            "gdna" => Some(RegionType::Gdna),
            "hic" => Some(RegionType::Hic),
            "illumina_p5" | "illuminap5" => Some(RegionType::IlluminaP5),
            "illumina_p7" | "illuminap7" => Some(RegionType::IlluminaP7),
            "index5" => Some(RegionType::Index5),
            "index7" => Some(RegionType::Index7),
            "linker" => Some(RegionType::Linker),
            "me1" => Some(RegionType::Me1),
            "me2" => Some(RegionType::Me2),
            "methyl" => Some(RegionType::Methyl),
            "named" => Some(RegionType::Named),
            "nextera_read1" | "nexteraread1" => Some(RegionType::NexteraRead1),
            "nextera_read2" | "nexteraread2" => Some(RegionType::NexteraRead2),
            "poly_a" | "polya" => Some(RegionType::PolyA),
            "poly_g" | "polyg" => Some(RegionType::PolyG),
            "poly_t" | "polyt" => Some(RegionType::PolyT),
            "poly_c" | "polyc" => Some(RegionType::PolyC),
            "s5" => Some(RegionType::S5),
            "s7" => Some(RegionType::S7),
            "truseq_read1" | "truseqread1" => Some(RegionType::TruseqRead1),
            "truseq_read2" | "truseqread2" => Some(RegionType::TruseqRead2),
            "umi" => Some(RegionType::Umi),
            // Handle Modality separately since it's an untagged enum
            s if Modality::from_str_case_insensitive(s).is_some() => Some(RegionType::Modality(
                Modality::from_str_case_insensitive(s).unwrap(),
            )),
            _ => None,
        }
    }
}

impl<'de> Deserialize<'de> for RegionType {
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: serde::Deserializer<'de>,
    {
        let s = String::deserialize(deserializer)?;
        RegionType::from_str_case_insensitive(&s)
            .ok_or_else(|| serde::de::Error::custom(format!("Invalid region type: {}", s)))
    }
}

#[derive(Deserialize, Serialize, Debug, Copy, Clone, PartialEq)]
#[serde(rename_all = "lowercase")]
pub enum SequenceType {
    Fixed,  // sequence string is known and fixed in length and nucleotide composition
    Random, // the sequence is not known a-priori
    Onlist, // the sequence is derived from an onlist
    Joined, // the sequence is created from nested regions and the regions property must contain Regions
}

impl SequenceType {
    pub fn is_fixed(&self) -> bool {
        matches!(self, SequenceType::Fixed)
    }

    pub fn is_joined(&self) -> bool {
        matches!(self, SequenceType::Joined)
    }
}

fn is_false(v: &bool) -> bool {
    !*v
}

#[derive(Deserialize, Serialize, Debug, Clone, PartialEq)]
pub struct Onlist {
    pub file_id: String,
    pub filename: String,
    pub filetype: String,
    pub filesize: u64,
    pub url: String,
    pub urltype: UrlType,
    pub location: Option<Location>,
    pub md5: String,
    /// When true, reverse-complement the extracted candidate sequence before matching
    /// against this whitelist. This ensures that barcodes appearing in reverse-complement
    /// orientation resolve to the same whitelist entry as the forward copy.
    #[serde(
        default,
        rename = "reverse_complement",
        skip_serializing_if = "is_false"
    )]
    pub rc: bool,
}

impl Onlist {
    /// Build an [`Onlist`] entry from a local path or remote URL.
    pub fn from_location(path_or_url: &str, rc: bool) -> Self {
        let (urltype, location) = if path_or_url.starts_with("https://") {
            (UrlType::Https, Some(Location::Remote))
        } else if path_or_url.starts_with("http://") {
            (UrlType::Http, Some(Location::Remote))
        } else if path_or_url.starts_with("ftp://") {
            (UrlType::Ftp, Some(Location::Remote))
        } else {
            (UrlType::Local, Some(Location::Local))
        };

        let filename = if urltype == UrlType::Local {
            Path::new(path_or_url)
                .file_name()
                .and_then(|s| s.to_str())
                .unwrap_or(path_or_url)
                .to_string()
        } else {
            path_or_url
                .rsplit('/')
                .next()
                .filter(|s| !s.is_empty())
                .unwrap_or(path_or_url)
                .to_string()
        };

        let filesize = if urltype == UrlType::Local {
            std::fs::metadata(path_or_url)
                .map(|m| m.len())
                .unwrap_or(0)
        } else {
            0
        };

        Self {
            file_id: filename.clone(),
            filename,
            filetype: "txt".to_string(),
            filesize,
            url: path_or_url.to_string(),
            urltype,
            location,
            md5: String::new(),
            rc,
        }
    }

    pub fn read(&self) -> Result<IndexSet<Vec<u8>>> {
        let file_path = if self.urltype == UrlType::Local {
            PathBuf::from(&self.url)
        } else {
            let cache_dir = home::home_dir().unwrap().join(".cache/seqspec");
            let downloader = Downloader::new(Some(cache_dir))?;
            downloader.retrieve(&self.url, Some(&self.filename), None, false)?
        };
        let reader = std::io::BufReader::new(crate::utils::open_file(file_path)?);
        reader.lines().map(|x| Ok(x?.into_bytes())).collect()
    }

    pub(crate) fn normalize_path<P: AsRef<Path>>(&mut self, work_dir: P) -> Result<()> {
        if self.urltype == UrlType::Local {
            self.url = crate::utils::normalize_path(work_dir, &mut self.url)?
                .to_str()
                .unwrap()
                .to_owned();
        }
        Ok(())
    }

    pub(crate) fn unnormalize_path<P: AsRef<Path>>(&mut self, work_dir: P) -> Result<()> {
        if self.urltype == UrlType::Local {
            self.url = crate::utils::unnormalize_path(work_dir, &mut self.url)?
                .to_str()
                .unwrap()
                .to_owned();
        }
        Ok(())
    }
}

#[derive(Deserialize, Serialize, Debug, Clone, Copy, PartialEq)]
#[serde(rename_all = "lowercase")]
pub enum Location {
    Local,
    Remote,
}

#[cfg(test)]
mod tests {
    use super::*;

    fn create_nested_region(depth: usize, id_prefix: &str) -> Region {
        if depth == 0 {
            return Region {
                region_id: format!("{}_leaf", id_prefix),
                region_type: RegionType::Barcode,
                name: "test".to_string(),
                sequence_type: SequenceType::Fixed,
                sequence: "ACGT".to_string(),
                min_len: 4,
                max_len: 4,
                onlist: None,
                subregions: vec![],
            };
        }

        Region {
            region_id: format!("{}_level_{}", id_prefix, depth),
            region_type: if depth == depth {
                RegionType::Modality(Modality::ATAC)
            } else {
                RegionType::Barcode
            },
            name: "test".to_string(),
            sequence_type: SequenceType::Joined,
            sequence: "".to_string(),
            min_len: 4,
            max_len: 4,
            onlist: None,
            subregions: vec![Arc::new(RwLock::new(create_nested_region(
                depth - 1,
                id_prefix,
            )))],
        }
    }

    #[test]
    fn test_nesting_depth() {
        // Create regions with different nesting depths
        let region_depth_1 = create_nested_region(1, "test1");
        let region_depth_2 = create_nested_region(2, "test2");
        let region_depth_3 = create_nested_region(3, "test3");

        // Test individual region depths
        assert_eq!(region_depth_1.get_nesting_depth(), 1);
        assert_eq!(region_depth_2.get_nesting_depth(), 2);
        assert_eq!(region_depth_3.get_nesting_depth(), 3);

        // Test LibSpec with exactly 2 levels
        let lib_spec_correct = LibSpec::new(vec![region_depth_2]).unwrap();
        assert_eq!(lib_spec_correct.get_max_nesting_depth(), 2);

        // Test LibSpec with too few levels
        let lib_spec_shallow = LibSpec::new(vec![region_depth_1]).unwrap();
        assert_eq!(lib_spec_shallow.get_max_nesting_depth(), 1);

        // Test LibSpec with too many levels
        let lib_spec_deep = LibSpec::new(vec![region_depth_3]).unwrap();
        assert_eq!(lib_spec_deep.get_max_nesting_depth(), 3);
    }
}
