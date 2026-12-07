<p align="center">
  <img src="https://img.shields.io/badge/Supabase-0B7A50?style=for-the-badge&amp;logo=supabase&amp;logoColor=white" alt="Supabase" height="28">
  <img src="https://img.shields.io/badge/Python-FFD43B?style=for-the-badge&amp;logo=python&amp;logoColor=306998" alt="Python" height="28">
  <img src="https://img.shields.io/badge/LLM-4F46E5?style=for-the-badge" alt="LLM" height="28">
</p>

<p align="center">
  <img src="https://avatars.githubusercontent.com/u/365505490?v=4&amp;s=384" alt="CRC-HUB logo" width="192" height="192">
</p>

# SiftGeo

SiftGeo helps you find colorectal cancer studies in NCBI GEO. Screen studies for relevance, check for raw or RSEM counts, and preview study and sample metadata for the [CRC Study Atlas](https://github.com/CRC-HUB/CRC_atlas).

**[Open SiftGeo](https://siftgeo.streamlit.app/)**

## Run locally

Use a sibling `CRC_platform` folder containing `Geo_studies_metadata.csv` and `geo_sample_metadata.csv`, or point `CRC_PLATFORM_ROOT` to their directory. To read the catalog from Supabase, set `SUPABASE_DATABASE_URL`. Set `OPENAI_API_KEY` to enable AI screening.

Run these commands from the SiftGeo checkout.

```powershell
python -m pip install -r requirements.txt
python -m streamlit run app.py
```

Open [the local app](http://127.0.0.1:8501/).
