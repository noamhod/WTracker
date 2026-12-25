# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The WTracker logo in the pages (the user, 25 Dec 2026): the tab icon and the logo next to the page title, in the
configuration editor (`wtracker web`), the event-display list and each event display. The pages carry them inline,
so they also show when a page is opened from the disk. The logo is the tree of the Weizmann Institute logo with two
tracks on it; tools/make_logo.py makes the files (logo.svg, favicon.png).

A page marks the places with the HTML comments LOGO and FAVICON (<!--WTRACKER-LOGO-->, <!--WTRACKER-FAVICON-->), so a
page that was not filled in shows nothing there."""
from __future__ import annotations

import base64
from functools import lru_cache
from importlib import resources

LOGO = "<!--WTRACKER-LOGO-->"
FAVICON = "<!--WTRACKER-FAVICON-->"


@lru_cache(maxsize=None)
def logo_svg() -> str:
    """The logo as inline SVG (its ink is the text colour of where it sits; size it with CSS: 441 x 351)."""
    return resources.files("wtracker.web").joinpath("logo.svg").read_text().strip()


@lru_cache(maxsize=None)
def favicon_link() -> str:
    """The <link> of the tab icon (a 64 x 64 PNG), as a data: URL."""
    png = resources.files("wtracker.web").joinpath("favicon.png").read_bytes()
    return f'<link rel="icon" type="image/png" href="data:image/png;base64,{base64.b64encode(png).decode()}">'


def brand(html: str) -> str:
    """The page with its logo and tab icon filled in."""
    return html.replace(FAVICON, favicon_link()).replace(LOGO, logo_svg())
