use std::collections::HashMap;

use anyhow::Result;
use reqwest::Client;
use serde::Deserialize;

use crate::types::{SearchData, SearchResponse, SearchResult};

#[derive(Debug, Clone)]
pub struct RCSBClient {
    client: reqwest::Client,
    search_url: String,
    data_url: String,
    graphql_url: String,
}

impl RCSBClient {
    pub fn new() -> Self {
        Self {
            client: Client::new(),
            search_url: "https://search.rcsb.org/rcsbsearch/v2/query".to_string(),
            data_url: "https://data.rcsb.org/rest/v1/core/entry/".to_string(),
            graphql_url: "https://data.rcsb.org/graphql".to_string(),
        }
    }

    pub async fn search(&self, query: &str) -> Result<Vec<SearchResult>> {
        let query = build_query(query);
        let res = self
            .client
            .post(&self.search_url)
            .json(&query)
            .timeout(std::time::Duration::from_secs(30))
            .send()
            .await?;

        if !res.status().is_success() {
            anyhow::bail!("RCSB API error: {} - {}", res.status(), res.text().await?);
        }

        let data: SearchResponse = res.json().await?;
        Ok(data.result_set)
    }

    pub async fn fetch_entry_data(&self, pdb_id: &str) -> Result<SearchData> {
        let url = format!("{}{}", self.data_url, pdb_id.to_uppercase());

        let res = self
            .client
            .get(&url)
            .timeout(std::time::Duration::from_secs(30))
            .send()
            .await?;

        if !res.status().is_success() {
            anyhow::bail!(
                "Failed to fetch entry data for {}: {}",
                pdb_id,
                res.status(),
            );
        }

        let data: SearchData = res.json().await?;
        Ok(data)
    }

    /// Fetch every entry's title and revision date in one request, keyed by
    /// PDB id. An entry the reply lacks or holds incomplete is left out.
    pub async fn fetch_entries_data(
        &self,
        pdb_ids: &[String],
    ) -> Result<HashMap<String, SearchData>> {
        let res = self
            .client
            .post(&self.graphql_url)
            .json(&entries_query(pdb_ids))
            .timeout(std::time::Duration::from_secs(30))
            .send()
            .await?;

        if !res.status().is_success() {
            anyhow::bail!("RCSB data API error: {}", res.status());
        }

        entries_data(res.json().await?)
    }

    pub async fn download_cif(&self, pdb_id: &str) -> Result<bytes::Bytes> {
        Ok(self.cif_response(pdb_id).await?.bytes().await?)
    }

    /// The wwPDB's response for a PDB id's gzipped mmCIF, its body unread.
    pub(crate) async fn cif_response(&self, pdb_id: &str) -> Result<reqwest::Response> {
        let url = format!(
            "https://files.wwpdb.org/download/{}.cif.gz",
            pdb_id.to_uppercase()
        );

        let res = self
            .client
            .get(&url)
            .timeout(std::time::Duration::from_secs(60))
            .send()
            .await?;

        if !res.status().is_success() {
            anyhow::bail!("Failed to download CIF for {}: {}", pdb_id, res.status(),);
        }

        Ok(res)
    }
}

impl Default for RCSBClient {
    fn default() -> Self {
        Self::new()
    }
}

/// A GraphQL query for the title and revision date of every id, the ids
/// passed as a variable rather than written into the query.
fn entries_query(pdb_ids: &[String]) -> serde_json::Value {
    serde_json::json!({
        "query": "query($ids: [String!]!) { entries(entry_ids: $ids) { \
            rcsb_id struct { title } rcsb_accession_info { revision_date } } }",
        "variables": { "ids": pdb_ids },
    })
}

/// The entries of a GraphQL reply to [`entries_query`], keyed by PDB id.
fn entries_data(reply: serde_json::Value) -> Result<HashMap<String, SearchData>> {
    let Some(entries) = reply.pointer("/data/entries").and_then(|e| e.as_array()) else {
        let message = reply
            .pointer("/errors/0/message")
            .and_then(|m| m.as_str())
            .unwrap_or("no entries in the reply");
        anyhow::bail!("RCSB data API error: {message}");
    };

    Ok(entries
        .iter()
        .filter_map(|entry| {
            let id = entry.get("rcsb_id")?.as_str()?.to_uppercase();
            Some((id, SearchData::deserialize(entry).ok()?))
        })
        .collect())
}

fn build_query(query: &str) -> serde_json::Value {
    serde_json::json!({
        "query": {
            "type": "terminal",
            "service": "full_text",
            "parameters": {
                "value": query
            }
        },
        "return_type": "entry",
        "request_options": {
            "sort": [{
                "sort_by": "score",
                "direction": "desc"
            }],
            "paginate": {
                "start": 0,
                "rows": 100
            }
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_entries_query_passes_ids_as_a_variable() {
        let ids = vec!["4HHB".to_string(), "1\" } x".to_string()];

        let query = entries_query(&ids);

        assert_eq!(query["variables"]["ids"], serde_json::json!(ids));
        assert!(!query["query"].as_str().unwrap().contains("4HHB"));
    }

    #[test]
    fn entries_are_read_by_id_skipping_unreadable_ones() {
        let reply = serde_json::json!({"data": {"entries": [
            {"rcsb_id": "4HHB", "struct": {"title": "HAEMOGLOBIN"},
             "rcsb_accession_info": {"revision_date": "2024-01-01T00:00:00Z"}},
            {"rcsb_id": "1ABC", "struct": {"title": null},
             "rcsb_accession_info": {"revision_date": "2024-01-01T00:00:00Z"}},
            null
        ]}});

        let entries = entries_data(reply).unwrap();

        assert_eq!(entries.len(), 1);
        assert_eq!(entries["4HHB"].struct_info.title, "HAEMOGLOBIN");
        assert_eq!(
            entries["4HHB"].rcsb_accession_info.revision_date,
            "2024-01-01T00:00:00Z"
        );
    }

    #[test]
    fn a_reply_without_entries_reports_the_error() {
        let reply = serde_json::json!({"data": null, "errors": [{"message": "bad query"}]});

        let error = entries_data(reply).unwrap_err();

        assert!(error.to_string().contains("bad query"), "{error}");
    }
}
