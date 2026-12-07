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

For selected studies, SiftGeo helps build a standardized database of the biological metadata reported for each study and its samples. The review records capture sample types, biological material, cohort groups, treatments, and experimental comparisons. SiftGeo also checks whether raw or RSEM counts are available.

The hosted application connects to the [CRC Study Atlas (CRC_atlas)](https://github.com/CRC-HUB/CRC_atlas) study and sample database in Supabase. It uses that catalog to identify studies that are already recorded.

**[Open SiftGeo](https://siftgeo.streamlit.app/)**

## Run locally

Use a sibling `CRC_platform` folder containing `Geo_studies_metadata.csv` and `geo_sample_metadata.csv`, or point `CRC_PLATFORM_ROOT` to their directory. To read the catalog from Supabase, set `SUPABASE_DATABASE_URL`. Set `OPENAI_API_KEY` to enable AI screening.

Run these commands from the SiftGeo checkout.

```powershell
python -m pip install -r requirements.txt
python -m streamlit run app.py
```

Open [the local app](http://127.0.0.1:8501/).
