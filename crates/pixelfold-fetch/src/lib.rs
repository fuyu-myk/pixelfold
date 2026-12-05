//! Pixelfold fetch: RCSB and AlphaFold structure search and download.

use std::fs::File;
use std::io::{BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::OnceLock;
use std::time::Duration;

use anyhow::{Context, Result, anyhow, bail};
use flate2::read::GzDecoder;
use serde::Deserialize;

pub mod client;
pub mod download;
pub mod types;

/// Download a structure's mmCIF and write it to `dest_dir/<ID>.cif`.
///
/// Ids prefixed `AF-` (for example `AF-P01542`) are AlphaFold DB UniProt
/// accessions, fetched from AlphaFold DB; every other id is a PDB id fetched
/// from the wwPDB. Blocking; returns the path to the written file.
pub fn fetch_cif(pdb_id: &str, dest_dir: &Path) -> Result<PathBuf> {
    let id = pdb_id.to_uppercase();
    std::fs::create_dir_all(dest_dir)?;
    let dest = dest_dir.join(format!("{id}.cif"));
    match id.strip_prefix("AF-") {
        Some(accession) => std::fs::write(&dest, fetch_alphafold_cif(accession)?)?,
        None => fetch_pdb_cif(&id, &dest)?,
    }

    Ok(dest)
}

/// Download the Chemical Component Dictionary entry of component `code` from
/// RCSB and write it to `dest_dir/<CODE>.cif`, or `None` when the dictionary
/// has no such component.
///
/// A code is one to five letters or digits; anything else (a co-folding
/// tool's `LIG_A`, a path) is refused before any request. Blocking; returns
/// the path to the written file.
pub fn fetch_ccd(code: &str, dest_dir: &Path) -> Result<Option<PathBuf>> {
    let code = code.to_uppercase();
    if !is_component_code(&code) {
        bail!("{code} is not a chemical component code");
    }
    let url = format!("https://files.rcsb.org/ligands/download/{code}.cif");
    let response = http_client()?.get(&url).send()?;
    if response.status() == reqwest::StatusCode::NOT_FOUND {
        return Ok(None);
    }
    if !response.status().is_success() {
        bail!(
            "failed to download the dictionary entry {code} from RCSB (HTTP {})",
            response.status()
        );
    }

    let text = response.bytes()?;
    std::fs::create_dir_all(dest_dir)?;
    let dest = dest_dir.join(format!("{code}.cif"));
    // Written aside and renamed into place, so an interrupted download never
    // leaves a cached entry short of its bonds.
    let partial = dest_dir.join(format!("{code}.cif.part"));
    std::fs::write(&partial, text)?;
    std::fs::rename(&partial, &dest)?;

    Ok(Some(dest))
}

/// Whether `code` can name a chemical component: one to five ASCII letters
/// or digits.
pub fn is_component_code(code: &str) -> bool {
    (1..=5).contains(&code.len()) && code.chars().all(|c| c.is_ascii_alphanumeric())
}

/// The process's blocking HTTP client, with a descriptive User-Agent and
/// request timeout. Some hosts (for example the AlphaFold DB API) reject
/// requests that send no User-Agent with `403 Forbidden`. Shared so that
/// every download after the first reuses its connections rather than paying
/// for a new TLS handshake.
fn http_client() -> Result<&'static reqwest::blocking::Client> {
    static CLIENT: OnceLock<reqwest::blocking::Client> = OnceLock::new();
    if let Some(client) = CLIENT.get() {
        return Ok(client);
    }
    let client = reqwest::blocking::Client::builder()
        .user_agent(concat!("pixelfold/", env!("CARGO_PKG_VERSION")))
        .timeout(Duration::from_secs(60))
        .build()
        .context("building HTTP client")?;

    Ok(CLIENT.get_or_init(|| client))
}

/// Download a PDB id's gzipped mmCIF from the wwPDB into `dest`.
fn fetch_pdb_cif(id: &str, dest: &Path) -> Result<()> {
    let url = format!("https://files.wwpdb.org/download/{id}.cif.gz");
    let response = http_client()?.get(&url).send()?;
    if !response.status().is_success() {
        bail!(
            "failed to download {id} from wwPDB (HTTP {})",
            response.status()
        );
    }

    write_gunzipped(response, dest).with_context(|| format!("downloading {id} from wwPDB"))
}

/// Decompress `gz` into `dest` as it is read, so a large entry's gunzip
/// overlaps its transfer instead of following it.
fn write_gunzipped(gz: impl Read, dest: &Path) -> Result<()> {
    let mut cif = Aside::create(dest)?;
    std::io::copy(&mut GzDecoder::new(gz), &mut cif)?;
    cif.commit()
}

/// The file a download is written to before it is renamed to `dest`.
pub(crate) fn part_path(dest: &Path) -> PathBuf {
    let mut part = dest.as_os_str().to_owned();
    part.push(".part");
    PathBuf::from(part)
}

/// A file written aside and renamed into place by [`Aside::commit`], so an
/// interrupted download never leaves a truncated file where the cache looks.
/// Dropped uncommitted, the part file is removed.
pub(crate) struct Aside {
    dest: PathBuf,
    part: PathBuf,
    out: Option<BufWriter<File>>,
    committed: bool,
}

impl Aside {
    pub(crate) fn create(dest: &Path) -> Result<Self> {
        let part = part_path(dest);
        let file = File::create(&part).with_context(|| format!("creating {}", part.display()))?;

        Ok(Self {
            dest: dest.to_path_buf(),
            part,
            out: Some(BufWriter::new(file)),
            committed: false,
        })
    }

    pub(crate) fn commit(mut self) -> Result<()> {
        if let Some(out) = self.out.take() {
            // Closed before the rename, which Windows may refuse on an open
            // file.
            drop(out.into_inner().map_err(|e| e.into_error())?);
        }
        std::fs::rename(&self.part, &self.dest)
            .with_context(|| format!("moving {} into place", self.dest.display()))?;
        self.committed = true;

        Ok(())
    }
}

impl Write for Aside {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.out.as_mut().expect("written before commit").write(buf)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.out.as_mut().expect("written before commit").flush()
    }
}

impl Drop for Aside {
    fn drop(&mut self) {
        if !self.committed {
            // Best effort: a part file left behind is overwritten next time.
            std::fs::remove_file(&self.part).ok();
        }
    }
}

/// Fetch an AlphaFold DB ModelCIF for a UniProt accession. The file URL and
/// its version is resolved through the AlphaFold DB API. The model file
/// itself is not compressed.
fn fetch_alphafold_cif(accession: &str) -> Result<Vec<u8>> {
    let client = http_client()?;
    let api = format!("https://alphafold.ebi.ac.uk/api/prediction/{accession}");
    let meta = client.get(&api).send()?;
    if !meta.status().is_success() {
        bail!(
            "failed to resolve AlphaFold prediction for {accession} (HTTP {})",
            meta.status()
        );
    }

    let predictions: Vec<AlphaFoldPrediction> = serde_json::from_slice(&meta.bytes()?)
        .with_context(|| format!("parsing AlphaFold API response for {accession}"))?;
    let cif_url = predictions
        .into_iter()
        .next()
        .ok_or_else(|| anyhow!("no AlphaFold prediction for {accession}"))?
        .cif_url;

    let response = client.get(&cif_url).send()?;
    if !response.status().is_success() {
        bail!(
            "failed to download AlphaFold model {cif_url} (HTTP {})",
            response.status()
        );
    }

    Ok(response.bytes()?.to_vec())
}

/// One prediction record from the AlphaFold DB API.
#[derive(Deserialize)]
struct AlphaFoldPrediction {
    #[serde(rename = "cifUrl")]
    cif_url: String,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_component_code_is_one_to_five_letters_or_digits() {
        for code in ["A", "STI", "0G6", "A1AAT"] {
            assert!(is_component_code(code), "{code}");
        }
        for code in ["", "LIG_A", "ABCDEF", "../x", "S I"] {
            assert!(!is_component_code(code), "{code}");
        }
    }

    pub(crate) fn gzipped(text: &[u8]) -> Vec<u8> {
        let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        std::io::Write::write_all(&mut gz, text).unwrap();
        gz.finish().unwrap()
    }

    #[test]
    fn a_gzipped_download_is_written_decompressed() {
        let dir = tempfile::tempdir().unwrap();
        let dest = dir.path().join("1ABC.cif");
        let text = b"data_1ABC\n_entry.id 1ABC\n".repeat(1000);

        write_gunzipped(&gzipped(&text)[..], &dest).unwrap();

        assert_eq!(std::fs::read(&dest).unwrap(), text);
        assert!(!part_path(&dest).exists());
    }

    #[test]
    fn a_truncated_download_leaves_nothing_behind() {
        let dir = tempfile::tempdir().unwrap();
        let dest = dir.path().join("1ABC.cif");
        let gz = gzipped(&b"data_1ABC\n".repeat(1000));

        assert!(write_gunzipped(&gz[..gz.len() / 2], &dest).is_err());

        assert!(!dest.exists());
        assert!(!part_path(&dest).exists());
    }

    #[test]
    fn downloads_share_one_client() {
        assert!(std::ptr::eq(http_client().unwrap(), http_client().unwrap()));
    }
}
