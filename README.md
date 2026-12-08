<p align="center">
  <img src="https://img.shields.io/badge/Supabase-0B7A50?style=for-the-badge&amp;logo=supabase&amp;logoColor=white" alt="Supabase" height="28">
  <img src="https://img.shields.io/badge/Python-FFD43B?style=for-the-badge&amp;logo=python&amp;logoColor=306998" alt="Python" height="28">
  <img src="https://img.shields.io/badge/LLM-4F46E5?style=for-the-badge" alt="LLM" height="28">
</p>

<p align="center">
  <img src="https://avatars.githubusercontent.com/u/365505490?v=4&amp;s=384" alt="CRC-HUB logo" width="192" height="192">
</p>

# SiftGeo

SiftGeo uses a large language model (LLM) to screen GEO Series (GSE) records from the NCBI Gene Expression Omnibus for relevance to the disease under study. The current workflow focuses on colorectal cancer.

For selected studies, SiftGeo helps build a standardized database of the biological metadata reported for each study and its samples. The review records capture sample types, biological material, cohort groups, treatments, and experimental comparisons. Studies advance to review only after passing CRC screening and verification of raw integer counts or RSEM expected counts.

SiftGeo reads the [CRC Study Atlas (CRC_atlas)](https://github.com/CRC-HUB/CRC_atlas) study and sample catalog in Supabase to show catalog totals, skip saved studies, and prepare review tables.

**[Open SiftGeo](https://siftgeo.streamlit.app/)**

## Run locally

Set `SUPABASE_DATABASE_URL` to the read-only CRC Atlas Postgres connection string in the environment or in `.streamlit/secrets.toml`. Set `OPENAI_API_KEY` in the environment or in the app's `.env` file to enable AI screening. SiftGeo stores screening and count-verification caches under `local_rebuild_inputs/` in this checkout.

Run these commands from the SiftGeo checkout.

```powershell
python -m pip install -r requirements.txt
python -m streamlit run app.py
```

Open [the local app](http://127.0.0.1:8501/).
