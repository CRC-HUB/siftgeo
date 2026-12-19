"""Streamlit entry point retained for deployed and local SiftGeo instances."""

import sys


if __name__ == "__main__":
    sys.dont_write_bytecode = True
    from app.main import run

    run()
