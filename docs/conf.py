"""Sphinx configuration for the lammpc Org manual."""

project = "lammpc"
author = "Rohit Goswami"
copyright = "2026-present, Rohit Goswami"

extensions = [
    "sphinx.ext.mathjax",
    "sphinx_copybutton",
    "sphinx_design",
    "sphinx_sitemap",
]

source_suffix = {".rst": "restructuredtext"}
master_doc = "index"

copybutton_prompt_text = r"\$ |>>> |\.\.\. "
copybutton_prompt_is_regexp = True

html_theme = "shibuya"
html_baseurl = "https://omnipotentrpc.github.io/lammpc/"
html_extra_path = ["robots.txt", "llms.txt"]
html_show_sourcelink = False
sitemap_url_scheme = "{link}"

html_theme_options = {
    "accent_color": "teal",
    "dark_code": True,
    "globaltoc_expand_depth": 1,
    "github_url": "https://github.com/OmniPotentRPC/lammpc",
    "nav_links": [
        {"title": "Getting started", "url": "getting-started"},
        {"title": "How-to", "url": "how-to"},
        {"title": "Explanation", "url": "explanation"},
        {"title": "Reference", "url": "reference"},
    ],
}

html_context = {
    "source_type": "github",
    "source_user": "OmniPotentRPC",
    "source_repo": "lammpc",
    "source_version": "main",
    "source_docs_path": "/docs/orgmode/",
}


def _edit_org_source(app, pagename, templatename, context, doctree):
    docs_path = context.get("source_docs_path", "/docs/orgmode/")
    if not docs_path.endswith("/"):
        docs_path += "/"
    user = context.get("source_user", "OmniPotentRPC")
    repo = context.get("source_repo", "lammpc")
    branch = context.get("source_version", "main")
    context["edit_source_url"] = (
        f"https://github.com/{user}/{repo}/blob/{branch}{docs_path}{pagename}.org"
    )
    context["page_source_suffix"] = ".org"


def setup(app):
    app.connect("html-page-context", _edit_org_source)
