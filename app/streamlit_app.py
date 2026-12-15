"""GenomeAlign Studio — Streamlit entry point.

Run from the repository root:
    streamlit run app/streamlit_app.py
"""

import sys
from pathlib import Path

APP_DIR = Path(__file__).resolve().parent
for path in (APP_DIR, APP_DIR.parent):
    if str(path) not in sys.path:
        sys.path.insert(0, str(path))

import streamlit as st  # noqa: E402

import ui  # noqa: E402

st.set_page_config(page_title="GenomeAlign Studio", page_icon="🧬", layout="wide",
                   initial_sidebar_state="collapsed")

pages = {key: (st.Page(path, title=label, default=True) if key == "home"
               else st.Page(path, title=label, url_path=key))
         for key, label, path in ui.PAGES}
current = st.navigation(list(pages.values()), position="hidden")
ui.inject_css()
active = next((key for key, page in pages.items() if page.title == current.title), "home")
ui.top_nav(active)
body = st.container()
ui.footer()  # rendered before the page body so it survives st.stop() inside a page
with body:
    current.run()
