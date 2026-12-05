use std::{
    fs,
    io::Write,
    path::{Path, PathBuf},
};

use anyhow::Result;
use flate2::write::GzDecoder;
use futures::stream::{Stream, StreamExt};

use crate::Aside;
use crate::client::RCSBClient;

pub struct DownloadManager {
    rscb_client: RCSBClient,
    output_dir: PathBuf,
    concurrency: usize,
}

impl DownloadManager {
    pub fn new(output_dir: PathBuf, concurrency: usize) -> Self {
        Self {
            rscb_client: RCSBClient::new(),
            output_dir,
            concurrency,
        }
    }

    pub async fn download_multiple(
        &self,
        pdb_ids: Vec<String>,
        mut progress_callback: impl FnMut(String, bool) + Send,
    ) -> Result<()> {
        fs::create_dir_all(&self.output_dir)?;

        let results = tokio_stream::iter(pdb_ids)
            .map(|id| {
                let client = self.rscb_client.clone();
                let output_dir = self.output_dir.clone();

                async move { Self::download_single(&client, &id, &output_dir).await }
            })
            .buffer_unordered(self.concurrency)
            .collect::<Vec<Result<String>>>()
            .await;

        for result in results {
            match result {
                Ok(pdb_id) => progress_callback(pdb_id, true),
                Err(e) => {
                    eprintln!("Download error: {}", e);
                }
            }
        }

        Ok(())
    }

    pub async fn download_single(
        client: &RCSBClient,
        pdb_id: &str,
        output_dir: &Path,
    ) -> Result<String> {
        let response = client.cif_response(pdb_id).await?;

        let file_pth = output_dir.join(format!("{}.cif", pdb_id.to_uppercase()));
        write_gunzipped_stream(response.bytes_stream(), &file_pth).await?;

        Ok(pdb_id.to_uppercase())
    }
}

/// Decompress a gzipped body into `dest` chunk by chunk as it arrives, so a
/// large entry's gunzip overlaps its transfer instead of following it.
async fn write_gunzipped_stream<E>(
    mut body: impl Stream<Item = Result<bytes::Bytes, E>> + Unpin,
    dest: &Path,
) -> Result<()>
where
    E: std::error::Error + Send + Sync + 'static,
{
    let mut cif = GzDecoder::new(Aside::create(dest)?);
    while let Some(chunk) = body.next().await {
        cif.write_all(&chunk?)?;
    }

    cif.finish()?.commit()
}

impl Clone for DownloadManager {
    fn clone(&self) -> Self {
        Self {
            rscb_client: self.rscb_client.clone(),
            output_dir: self.output_dir.clone(),
            concurrency: self.concurrency,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tests::gzipped;

    fn chunks(
        gz: &[u8],
    ) -> impl futures::Stream<Item = Result<bytes::Bytes, std::io::Error>> + Unpin {
        futures::stream::iter(
            gz.chunks(7)
                .map(|chunk| Ok(bytes::Bytes::copy_from_slice(chunk)))
                .collect::<Vec<_>>(),
        )
    }

    #[test]
    fn a_streamed_download_is_written_decompressed() {
        let dir = tempfile::tempdir().unwrap();
        let dest = dir.path().join("1ABC.cif");
        let text = b"data_1ABC\n_entry.id 1ABC\n".repeat(1000);

        futures::executor::block_on(write_gunzipped_stream(chunks(&gzipped(&text)), &dest))
            .unwrap();

        assert_eq!(fs::read(&dest).unwrap(), text);
        assert!(!crate::part_path(&dest).exists());
    }

    #[test]
    fn a_truncated_stream_leaves_nothing_behind() {
        let dir = tempfile::tempdir().unwrap();
        let dest = dir.path().join("1ABC.cif");
        let gz = gzipped(&b"data_1ABC\n".repeat(1000));

        let written =
            futures::executor::block_on(write_gunzipped_stream(chunks(&gz[..gz.len() / 2]), &dest));

        assert!(written.is_err());
        assert!(!dest.exists());
        assert!(!crate::part_path(&dest).exists());
    }
}
