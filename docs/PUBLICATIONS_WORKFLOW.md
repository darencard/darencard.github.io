# Automated Publications & Zotero Master Copy Workflow

This site uses **Zotero as the editable master database** for your publications, paired with automated monthly discovery from **ORCID** (`0000-0002-1629-5726`) and **OpenAlex** (`A5036483166`).

> **Why not scrape Google Scholar directly?** Google Scholar has no official public API and actively blocks automated scrapers with CAPTCHAs. Instead, ORCID + OpenAlex provide stable, structured, rate-limit-friendly APIs for discovering new papers, citation counts, institutions, and collaborator countries—while your **Google Scholar profile (`umOwsMAAAAAJ`)** stays prominently linked for readers.

## How the Workflow Works

1. **Monthly discovery (`scripts/zotero-sync.mjs --discover`)**
   - Queries **ORCID** and **OpenAlex** for works tied to your ORCID.
   - Compares DOIs and normalized titles against your existing Zotero library.
   - Adds **only new papers** into Zotero, tagged `auto-imported` and `needs-review`.
   - **Never overwrites** manual edits you have already made in Zotero.
2. **Manual curation & PDF renaming in Zotero**
   - Review any `needs-review` items in Zotero (fix author symbols, journal capitalization, or page numbers).
   - Attach the PDF and rename it automatically using **Zotero 7's built-in filename renaming** (or the **Attanger** / **ZotFile** plugin) with a pattern matching your existing library (`public/assets/pdfs/`):
     ```
     {{ firstCreator suffix="_" }}{{ year suffix="_" }}{{ publicationTitle case="title" suffix="_" }}{{ title truncate="80" }}
     ```
     (Produces names like `Card_2023_Animals_Genome_evolution_and_the_future_of_phylogenomics.pdf`.)
3. **Export to website (`scripts/zotero-sync.mjs --export`)**
   - Pulls your curated Zotero collection via the Zotero Web API v3.
   - Writes `src/data/publications.json` and links matching PDFs from `public/assets/pdfs/`.
4. **Impact Summary (`scripts/fetch-impact.mjs`)**
   - Queries OpenAlex and writes `src/data/impact.json`, powering the interactive **Impact Summary** dashboard at the top of `/publications/` (citation trends, collaborating institutions, countries, and top journals).

## Setup (One-Time)

1. In Zotero (**Settings → Security → Applications** or https://www.zotero.org/settings/keys), create a private API key with **read/write access** to your library and note your numeric **User ID**.
2. Create a Zotero collection (e.g., `My Publications`) and note its collection key from the URL/API.
3. In GitHub (**Settings → Secrets and variables → Actions**), add:
   - `ZOTERO_LIBRARY_ID`
   - `ZOTERO_API_KEY`
   - `ZOTERO_COLLECTION_KEY` (optional, recommended so only your own papers export)

## Local Commands

```bash
# Refresh citation trends, institutions, and countries from OpenAlex
node scripts/fetch-impact.mjs

# Preview any new works found on ORCID/OpenAlex (no secrets needed)
node scripts/zotero-sync.mjs --dry-run

# Push new papers into Zotero (tagged auto-imported & needs-review)
node scripts/zotero-sync.mjs --discover

# Export curated Zotero master library to src/data/publications.json
node scripts/zotero-sync.mjs --export
```
