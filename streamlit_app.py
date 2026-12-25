"""Bioinformatics Tool — repaired version of the original educational Streamlit app.

Run: python -m streamlit run streamlit_app.py
Dependencies: see requirements.txt (tested versions, Python 3.11–3.12).
Local accounts/forms use SQLite; no external email or analytics services are connected.
"""
import base64
import hashlib
import html
from urllib.parse import urlsplit, urlunsplit, urlencode
import ipaddress
import hmac
import os
import re
import secrets
import sqlite3
import threading
import time
import http.client
from datetime import datetime, timezone
from urllib.request import Request, urlopen
from urllib.error import HTTPError, URLError
from contextlib import closing
from pathlib import Path
from difflib import SequenceMatcher

import streamlit as st
import pandas as pd
import numpy as np
from Bio.Align import PairwiseAligner

# Page configuration must precede rendering.
MAX_SEQUENCE_LENGTH = 100_000
MAX_ALIGNMENT_LENGTH = 2_000
DB_PATH = Path(os.environ.get("BIO_APP_DB", str(Path(__file__).with_name("bio_app_data.sqlite3"))))

def show_image(filename, caption):
    # Every original illustration travels with this file. The encoded data is
    # split into short, complete string literals to avoid long-line truncation.
    data = base64.b64decode(EMBEDDED_IMAGES[filename], validate=True)
    st.image(data, caption=t(caption), width="stretch")

def display_image():
    show_image('display_image.jpg', caption='Title Page')


def display_image1():
    show_image('display_image1.jpg', caption='About Us')


def display_image2():
    show_image('display_image2.png', caption='Nucleotide count illustration')


def display_image3():
    show_image('display_image3.jpg', caption='K-mer analysis illustration')


def display_image4():
    show_image('display_image4.jpg', caption='Gene finding illustration')


def display_image5():
    show_image('display_image5.png', caption='Hamming distance illustration')


def display_image6():
    show_image('display_image6.png', caption='Reverse complement illustration')


def display_image7():
    show_image('display_image7.jpg', caption='GC content illustration')


def display_image8():
    show_image('display_image8.jpg', caption='Transcription illustration')


def display_image9():
    show_image('display_image9.jpg', caption='Translation illustration')


def display_image10():
    show_image('display_image10.png', caption='Sequence similarity illustration')


def display_image11():
    show_image('display_image11.png', caption='Global alignment illustration')


def display_image12():
    show_image('display_image12.png', caption='Local alignment illustration')


def display_image13():
    show_image('display_image13.jpg', caption='Bioinformatics illustration')


def display_image14():
    show_image('display_image14.png', caption='Illustrative sample certificate — not a credential held by this app')


def display_image15():
    show_image('display_image15.jpg', caption='Frequently asked questions illustration')


def display_image16():
    show_image('display_image16.jpg', caption='Security illustration')


def display_image17():
    show_image('display_image17.png', caption='Privacy illustration')


def display_image18():
    show_image('display_image18.jpg', caption='Terms illustration')


def display_image19():
    show_image('display_image19.jpg', caption='Illustrative bioinformatics research workflow')


LANGUAGE_NAMES = {"English":"English", "Spanish":"Español", "French":"Français",
                  "German":"Deutsch", "Gujarati":"ગુજરાતી", "Hindi":"हिन्दी",
                  "Chinese":"中文", "Japanese":"日本語"}
def current_language():
    return st.session_state.get("selected_language", "English")

def translate_text(text, language):
    if not isinstance(text, str) or language == "English":
        return text
    translations = TRANSLATIONS.get(text)
    if translations is None:
        return text
    return translations[list(LANGUAGE_NAMES).index(language) - 1]

def t(text):
    return translate_text(text, current_language())

def label_formatter():
    language = current_language()
    return lambda value: translate_text(value, language)

def t_error(message):
    if message.startswith("Sequence is too long"):
        return t("Sequence exceeds the allowed length.")
    if message.startswith("Enter only "):
        return t("Invalid sequence. Use only the allowed bases; no FASTA headers.")
    return t(message)

# Translation table is embedded below.

def connect_db():
    """A local, persistent demo database. Never import the old pickle file."""
    DB_PATH.parent.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(DB_PATH, timeout=10)
    conn.row_factory = sqlite3.Row
    conn.executescript("""
        CREATE TABLE IF NOT EXISTS users (
            username TEXT PRIMARY KEY COLLATE NOCASE,
            name TEXT NOT NULL,
            email TEXT NOT NULL,
            password_hash TEXT NOT NULL,
            bio TEXT NOT NULL DEFAULT ''
        );
        CREATE TABLE IF NOT EXISTS submissions (
            id INTEGER PRIMARY KEY,
            kind TEXT NOT NULL,
            name TEXT,
            email TEXT,
            message TEXT,
            created_at TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP
        );
        CREATE TABLE IF NOT EXISTS newsletter (
            email TEXT PRIMARY KEY COLLATE NOCASE,
            created_at TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP
        );
    """)
    return conn

def hash_password(password):
    salt = secrets.token_hex(16)
    digest = hashlib.pbkdf2_hmac("sha256", password.encode(), bytes.fromhex(salt), 600_000)
    return salt + ":" + digest.hex()

def verify_password(password, stored_hash):
    try:
        salt, expected = stored_hash.split(":", 1)
        actual = hashlib.pbkdf2_hmac("sha256", password.encode(), bytes.fromhex(salt), 600_000)
        return hmac.compare_digest(actual.hex(), expected)
    except (AttributeError, ValueError, TypeError):
        return False

def is_valid_email(email):
    return bool(re.fullmatch(r"[^@\s]+@[^@\s]+\.[^@\s]+", email.strip()))

def register_user(username, password, name, email, bio=""):
    username, name, email = username.strip(), name.strip(), email.strip().lower()
    if not re.fullmatch(r"[A-Za-z0-9_.-]{3,40}", username):
        return "Choose a username of 3–40 letters, numbers, dots, underscores or hyphens."
    if not name or not is_valid_email(email):
        return "Enter your name and a valid email address."
    if not 8 <= len(password) <= 128:
        return "Choose a password between 8 and 128 characters."
    try:
        with closing(connect_db()) as conn, conn:
            conn.execute("INSERT INTO users VALUES (?, ?, ?, ?, ?)",
                         (username, name, email, hash_password(password), bio.strip()))
    except sqlite3.IntegrityError:
        return "Username already taken."
    except (OSError, sqlite3.Error):
        return "Local account database is unavailable."
    return None

def authenticate(username, password):
    if not username.strip() or not password or len(password) > 128:
        return False
    with closing(connect_db()) as conn:
        row = conn.execute("SELECT * FROM users WHERE username = ?", (username.strip(),)).fetchone()
    return dict(row) if row and verify_password(password, row["password_hash"]) else None

def authentication_sidebar():
    st.sidebar.header(t("Account (optional)"))
    st.sidebar.caption(t("Local demo accounts. Do not reuse a real account password."))
    if st.session_state.get("user"):
        st.sidebar.success(t("Signed in as") + " " + st.session_state["user"])
        if st.sidebar.button(t("Log out")):
            st.session_state.pop("user", None)
            st.rerun()
        return
    with st.sidebar.form("login_form", clear_on_submit=True):
        username = st.text_input(t("Username"))
        password = st.text_input(t("Password"), type="password")
        if st.form_submit_button(t("Login")):
            try:
                user = authenticate(username, password)
                if user:
                    st.session_state["user"] = user["username"]
                    st.rerun()
                else:
                    st.error(t("Invalid username or password."))
            except (OSError, sqlite3.Error):
                st.error(t("Local account database is unavailable."))
    st.sidebar.button(t("Create an account"), on_click=go_to, args=("Signup Page",))

def signup_page():
    st.title(t("Sign Up"))
    st.caption(t("Creates a local demo account; no email verification is sent."))
    with st.form("signup_form", clear_on_submit=True):
        username = st.text_input(t("Choose a Username"))
        name = st.text_input(t("Full Name"))
        email = st.text_input(t("Email Address"))
        password = st.text_input(t("Password"), type="password")
        confirm = st.text_input(t("Confirm Password"), type="password")
        bio = st.text_area(t("Short Bio (optional)"))
        if st.form_submit_button(t("Sign Up")):
            if password != confirm:
                st.error(t("Passwords do not match."))
            else:
                error = register_user(username, password, name, email, bio)
                if error:
                    st.error(t(error))
                else:
                    st.success(t("Account created! Sign in using the sidebar."))

def save_submission(kind, name="", email="", message=""):
    try:
        with closing(connect_db()) as conn, conn:
            conn.execute("INSERT INTO submissions (kind,name,email,message) VALUES (?,?,?,?)",
                         (kind, name.strip(), email.strip().lower(), message.strip()))
        return True
    except (OSError, sqlite3.Error):
        st.error(t("Unable to save the submission. Check the database permissions."))
        return False

def contact_page():
    st.title(t("Contact Us"))
    st.caption(t("Messages are saved in the local app database. No email is sent."))
    with st.form("contact_form", clear_on_submit=True):
        name = st.text_input(t("Your Name"))
        email = st.text_input(t("Your Email"))
        message = st.text_area(t("Your Message"))
        if st.form_submit_button(t("Submit")):
            if not name.strip() or not message.strip() or not is_valid_email(email):
                st.error(t("Provide a name, valid email, and message."))
            elif save_submission("contact", name, email, message):
                st.success(t("Message saved locally."))

def feedback_page():
    st.title(t("Feedback"))
    st.caption(t("Feedback is stored locally; do not include sensitive information."))
    with st.form("feedback_form", clear_on_submit=True):
        feedback = st.text_area(t("Share your thoughts"))
        if st.form_submit_button(t("Submit Feedback")):
            if not feedback.strip():
                st.error(t("Enter feedback before submitting."))
            elif save_submission("feedback", message=feedback):
                st.success(t("Thank you! Feedback saved locally."))

def newsletter_page():
    st.title(t("Newsletter Signup"))
    st.caption(t("Stores an opt-in locally. No newsletter delivery service is connected."))
    with st.form("newsletter_form", clear_on_submit=True):
        email = st.text_input(t("Enter your email"))
        if st.form_submit_button(t("Subscribe")):
            if not is_valid_email(email):
                st.error(t("Please enter a valid email address."))
            else:
                try:
                    with closing(connect_db()) as conn, conn:
                        conn.execute("INSERT OR IGNORE INTO newsletter(email) VALUES (?)",
                                     (email.strip().lower(),))
                    st.success(t("Newsletter preference saved locally."))
                except (OSError, sqlite3.Error):
                    st.error(t("Unable to save subscription."))

def unsubscribe_page():
    st.title(t("Unsubscribe"))
    st.caption(t("Removes the address from the local demo subscription list."))
    with st.form("unsubscribe_form", clear_on_submit=True):
        email = st.text_input(t("Enter your email"))
        if st.form_submit_button(t("Unsubscribe")):
            if not is_valid_email(email):
                st.error(t("Please enter a valid email address."))
            else:
                try:
                    with closing(connect_db()) as conn, conn:
                        deleted = conn.execute("DELETE FROM newsletter WHERE email = ?",
                                               (email.strip().lower(),)).rowcount
                    st.success(t("Subscription removed.") if deleted else t("No subscription found for that email."))
                except (OSError, sqlite3.Error):
                    st.error(t("Unable to update subscription."))

TOOL_EXAMPLES = {
    "Nucleotide Count": {"nucleotide_input": "ACGTACGT"},
    "K-mer Analysis": {"kmer_input": "ATATA", "kmer_k": 2},
    "Gene Finding": {"gene_input": "CATGAAATAA"},
    "Hamming Distance": {"hamming_seq1": "ATGC", "hamming_seq2": "ACGT"},
    "Reverse Complement": {"reverse_input": "ATGC"},
    "GC Content": {"gc_input": "ACGTACGT"},
    "Transcription": {"transcription_input": "ATGAAATGA"},
    "Translation": {"translation_input": "ATGAAATAG"},
    "Sequence Alignment": {"similarity_seq1": "ACGT", "similarity_seq2": "ACGA"},
    "Global Alignment": {"global_seq1": "ACGT", "global_seq2": "ACG"},
    "Local Alignment": {"local_seq1": "TTACGTT", "local_seq2": "GGACGAA"},
}
TOOL_HELP = {
    "Nucleotide Count": "Count the four DNA bases.",
    "K-mer Analysis": "Count overlapping windows of k bases.",
    "Gene Finding": "Locate candidate open reading frames, not confirmed genes.",
    "Hamming Distance": "Count mismatched positions in equal-length sequences.",
    "Reverse Complement": "Reverse DNA and swap complementary bases.",
    "GC Content": "Find the percentage of G and C bases.",
    "Transcription": "Convert coding or template DNA to RNA.",
    "Translation": "Convert codons into amino acid symbols.",
    "Sequence Alignment": "Estimate symmetric text-block similarity.",
    "Global Alignment": "Compare two entire sequences.",
    "Local Alignment": "Find the highest-scoring matching region.",
}
def launch_demo(page):
    # Apply example values at the start of the destination render.
    st.session_state["pending_example"] = page
    go_to(page)

def try_free_page():
    st.title(t("Try for Free"))
    st.button(t("Sequence Workspace"), key="try_workspace",on_click=go_to,args=("Sequence Workspace",))
    st.write(t("All educational tools are free to use without an account."))
    st.write(t("Choose an analysis and load a working sample. You can edit the sample on the tool page."))
    selected = st.selectbox(t("Choose a tool"), list(TOOL_EXAMPLES), format_func=label_formatter(), key="demo_tool")
    st.info(t(TOOL_HELP[selected]))
    st.code("\n".join(str(v) for v in TOOL_EXAMPLES[selected].values()), language=None)
    st.button(t("Run sample"), type="primary", on_click=launch_demo, args=(selected,))
    st.button(t("Try Nucleotide Count"), on_click=launch_demo, args=("Nucleotide Count",))
    st.button(t("Explore the interactive examples"), on_click=go_to, args=("Interactive Page",))

def learn_more_page():
    st.title(t("Learn More"))
    st.button(t("Sequence Workspace"), key="learn_workspace",on_click=go_to,args=("Sequence Workspace",))
    st.write(t("Explore the tools below. Open an analysis with a sample input or read the quick-reference guide."))
    for page, description in TOOL_HELP.items():
        c1, c2 = st.columns([3, 1])
        c1.markdown("**" + t(page) + "**")
        c1.write(t(description))
        c2.button(t("Try example"), key="learn_" + page, on_click=launch_demo, args=(page,))
    st.download_button(t("Download guide"), localized_guide(), "bioinformatics_guide.txt", "text/plain")
    st.button(t("Explore the interactive examples"), on_click=go_to, args=("Interactive Page",))
    display_image19()

RESOURCE_GUIDE = """Bioinformatics Tool — quick reference

Nucleotide count: Count A, C, G, T.
GC content: 100 × (G + C) / sequence length.
K-mers: Count overlapping windows of k bases.
Hamming distance: Number of different positions in equal-length strings.
Reverse complement: Reverse the sequence, then swap A/T and C/G.
Transcription: For 5′ to 3′ coding DNA, replace T with U.
Translation: Read complete codons in the selected reading frame.
Gene finding: Candidate open reading frames, not confirmed genes.
Alignment: Global compares full strings; local compares the best matching region.
Use only public or synthetic sequences. This is an educational demo.
"""

def localized_guide():
    if current_language() == "English":
        return RESOURCE_GUIDE
    return t("Bioinformatics Tool — quick reference") + "\n\n" + "\n".join(
        t(name) + ": " + t(description) for name, description in TOOL_HELP.items()
    ) + "\n" + t("Use only public or synthetic sequences. This is an educational demo.")

def lead_magnet():
    st.title(t("Free Resource"))
    st.write(t("Download the bioinformatics quick-reference guide."))
    st.download_button(t("Download guide"), localized_guide(), "bioinformatics_guide.txt", "text/plain")

def downloadable_content():
    st.title(t("Downloadable Content"))
    st.download_button(t("Download bioinformatics guide"), localized_guide(), "bioinformatics_guide.txt", "text/plain")

def chatbot():
    st.title(t("Bioinformatics Chatbot"))
    st.caption(t("Rule-based educational helper, not a generative AI model."))
    messages = st.session_state.setdefault("messages", [])
    for message in messages:
        with st.chat_message(message["role"]):
            st.write(t(message["text"]) if message["role"] == "assistant" else message["text"])
    topic = st.selectbox(t("Choose a topic"), list(TOOL_HELP), format_func=label_formatter(), key="chat_topic")
    if st.button(t("Explain topic")):
        messages.extend([{"role":"user","text":t(topic)}, {"role":"assistant","text":TOOL_HELP[topic]}])
        st.rerun()
    if query := st.chat_input(t("Ask about a bioinformatics tool")):
        query = query.strip()
        if query:
            matched = next((tool for tool in TOOL_HELP if
                            tool.casefold() in query.casefold() or
                            t(tool).casefold() in query.casefold()), None)
            response = TOOL_HELP[matched] if matched else "Choose a topic above for an explanation."
            messages.extend([{"role":"user","text":query},{"role":"assistant","text":response}])
            st.rerun()
    if st.button(t("Clear chat")):
        messages.clear()
        st.rerun()

def footer():
    st.divider()
    st.caption(t("Bioinformatics Tool • Educational project. Results are not clinical interpretations."))

def go_to(page):
    st.session_state["page_choice"] = page

def top_navigation():
    cols = st.columns(6)
    for col, (label, page) in zip(cols, [
        ("Home", "Title Page"), ("DNA Tools", "Nucleotide Count"),
        ("Alignments", "Global Alignment"), ("Sequence Workspace", "Sequence Workspace"), ("Learn More", "Learn More"), ("Try for Free", "Try Free")
    ]):
        col.button(t(label), key="nav_" + page, on_click=go_to, args=(page,), width="stretch")

def search_bar(pages):
    query = st.sidebar.text_input(t("Search pages"), placeholder=t("e.g. GC content"), key="page_search")
    if query.strip():
        results = [page for page in pages if query.casefold().strip() in page.casefold() or query.casefold().strip() in t(page).casefold()]
        if not results:
            st.sidebar.caption(t("No matching pages."))
        for result in results:
            st.sidebar.button(t(result), key="search_" + result, on_click=go_to, args=(result,))

def error_404():
    apply_background_color("#F8D7DA")
    st.error(t("Page not found."))
    st.button(t("Back home"), on_click=go_to, args=("Title Page",))

def clean_public_url(raw):
    try:
        u = urlsplit(raw or "")
        host = u.hostname
        if u.scheme != "https" or not host or u.username or u.password or "." not in host:
            return ""
        if host.endswith((".local", ".localhost")) or host == "localhost":
            return ""
        try:
            if not ipaddress.ip_address(host).is_global:
                return ""
        except ValueError:
            pass
        return urlunsplit(("https", u.netloc, u.path or "/", "", ""))
    except ValueError:
        return ""

def public_app_url():
    return clean_public_url(os.environ.get("BIO_APP_PUBLIC_URL")) or clean_public_url(st.context.url)

def share_links(url):
    return {
        "X / Twitter": "https://twitter.com/intent/tweet?" + urlencode({"url": url, "text": t("Welcome to Bioinformatics Tool")}),
        "Facebook": "https://www.facebook.com/sharer/sharer.php?" + urlencode({"u": url}),
        "LinkedIn": "https://www.linkedin.com/sharing/share-offsite/?" + urlencode({"url": url}),
        "Instagram": "https://www.instagram.com/",
    }

def snapchat_embed(url):
    # Snap's Creative Kit Web, isolated from the app and loaded on demand.
    return (
        '<html><body><div class="snapchat-creative-kit-share" data-theme="light" '
        'data-size="large" data-text="true" data-share-url="' + html.escape(url, quote=True) + '"></div>'
        '<script src="https://sdk.snapkit.com/js/v1/create.js" async></script></body></html>'
    )

def add_social_sharing_buttons():
    st.subheader(t("Share this app"))
    url = public_app_url()
    if not url:
        st.caption(t("Sharing is available after public HTTPS deployment."))
        return
    links = share_links(url)
    columns = st.columns(5)
    for column, (name, target) in zip(columns, links.items()):
        column.link_button(t(name), target, width="stretch", key="share_" + name)
    if columns[4].button(t("Snapchat"), key="share_snapchat", width="stretch"):
        st.session_state["show_snapchat"] = not st.session_state.get("show_snapchat", False)
    if st.session_state.get("show_snapchat", False):
        st.iframe(snapchat_embed(url), height=65, alt="Snapchat Creative Kit")
        st.link_button(t("Open Snapchat Web"), "https://web.snapchat.com/")
    st.caption(t("Copy the link below and paste it into Instagram or Snapchat if direct sharing is unavailable."))
    st.code(url, language=None, wrap_lines=True)

def light_palette(color):
    # Preserve already-light colors, lighten darker hues to at least WCAG AAA contrast.
    rgb = [int(color[i:i+2], 16) for i in (1,3,5)]
    def luminance(values):
        return sum(w * (v/255/12.92 if v/255 <= .04045 else ((v/255+.055)/1.055)**2.4)
                   for w,v in zip((.2126,.7152,.0722), values))
    for white in range(0, 101):
        candidate = [round(c*(1-white/100)+255*white/100) for c in rgb]
        if (luminance(candidate)+.05)/(luminance([17]*3)+.05) >= 8:
            return "#" + "".join(f"{c:02X}" for c in candidate)
    return "#FFFFFF"

PAGE_BASE_COLORS = {
    "Title Page":"#D6EAF8", "Nucleotide Count":"#FFC0CB", "K-mer Analysis":"#008000",
    "Gene Finding":"#00FF00", "Hamming Distance":"#D3D3D3", "Reverse Complement":"#FFD700",
    "GC Content":"#A52A2A", "Transcription":"#FFA500", "Translation":"#FAD7A0",
    "Sequence Alignment":"#808000", "Global Alignment":"#E0FFFF", "Local Alignment":"#FFDEAD",
    "Interactive Page":"#24A19C", "Chatbot":"#8B5CF6", "About Us":"#F4ECF7",
    "Testimonials Page":"#1656AD", "Certifications Page":"#401E12", "FAQs Page":"#F0CB07",
    "Security Page":"#808080", "Privacy Policy":"#00B496", "Terms of Service":"#3C20A3",
    "Contact Us":"#F472B6", "Feedback":"#60A5FA", "Newsletter":"#FB923C",
    "UNSUBSCRIBE HERE":"#C084FC", "Lead Magnet":"#38BDF8", "Downloadable Content":"#2D9981",
    "Signup Page":"#F87171", "Learn More":"#7C9C43", "Try Free":"#10B981",
    "Sequence Workspace":"#C4DBF1",
}
PAGE_COLORS = {page: light_palette(color) for page, color in PAGE_BASE_COLORS.items()}

def page_color_css(color):
    return f"""<style>
    .stApp, [data-testid="stAppViewContainer"], [data-testid="stMain"], [data-testid="stHeader"] {{
        background-color: {color} !important; color: #111111 !important;
    }}
    [data-testid="stSidebar"] {{background-color:#f0f4f8 !important; color:#111111 !important;}}
    [data-testid="stMain"] :is(h1,h2,h3,h4,h5,h6,p,label),
    [data-testid="stSidebar"] :is(h1,h2,h3,h4,p,label),
    [data-testid="stMetricValue"], [data-testid="stMetricLabel"],
    [data-testid="stImageCaption"], [data-testid="stCaptionContainer"],
    [data-testid="stWidgetLabel"], [data-testid="stMarkdownContainer"] {{
        color: #111111 !important;
    }}
    [data-testid="stMain"] div[data-testid="stImage"] {{padding:8px;border-radius:10px;overflow:hidden;}}
    [data-testid="stMain"] div[data-testid="stImage"] img {{
        object-fit:contain;max-height:440px;width:100%;border-radius:6px;background:#fff;
    }}
    [data-testid="stTextInput"] input, [data-testid="stTextArea"] textarea,
    [data-testid="stNumberInput"] input {{background:#fff !important;color:#111 !important;}}
    [data-testid="stMain"] button[kind="primary"], [data-testid="stSidebar"] button[kind="primary"] {{
        background:#B8E6BC !important; color:#111 !important; border:1px solid #176A54 !important;
    }}
    [data-testid="stMain"] :is(button[kind="secondary"], a[kind="secondary"]),
    [data-testid="stSidebar"] button[kind="secondary"] {{
        background:#fff !important; color:#111 !important; border:1px solid #64748b !important;
    }}
    [data-testid="stMain"] button:hover, [data-testid="stSidebar"] button:hover {{
        border-color:#176A54 !important;
    }}
    [data-testid="stCode"] {{background:#f8fafc !important;}}
    [data-testid="stCode"] pre, [data-testid="stCode"] code {{color:#111 !important;}}
    .bio-hero h1,.bio-hero p,.bio-feature h3,.bio-feature p {{color:#111 !important;}}
    </style>"""

def apply_background_color(color):
    # Pages are styled centrally; high-contrast preference takes precedence.
    pass

def high_contrast_css():
    return page_color_css("#FFFFFF")

def large_text_css():
    return """<style>.stApp p, .stApp label, .stApp button {font-size: 1.2rem !important;}</style>"""

def gray_scale_css():
    return """<style>.stApp {filter: grayscale(1);}</style>"""

def homepage():
    # Original green hero and light-gray feature panels, with readable text.
    st.markdown("""
    <style>
    .bio-hero {
        background: #B8E6BC; color: #111111; text-align:center;
        padding: 38px 20px; border-radius: 8px;
        box-shadow: 0 3px 10px rgba(0,0,0,.15);
    }
    .bio-hero h1 {margin:0; padding:0 0 10px;}
    .bio-hero p {margin:0;}
    .bio-feature {
        background: #F1F1F1; color: #111111; text-align:center;
        padding: 18px 16px; border-radius: 8px; min-height: 120px;
        box-shadow: 0 2px 4px rgba(0,0,0,.10);
    }
    .bio-feature h3 {padding-top:0;}
    [data-testid="stMain"] button[kind="primary"] {
        background: #FFC107; color: #222; border-color: #B88900;
    }
    [data-testid="stMain"] button[kind="primary"] p {color: #222 !important;}
    </style>
    """, unsafe_allow_html=True)
    st.markdown('<div class="bio-hero"><h1>' + t("Welcome to Bioinformatics Tool") + ' 🧬</h1><p>' + t("An educational toolkit for DNA sequence analysis, alignment and interactive biology simulations.") + '</p></div>', unsafe_allow_html=True)
    actions = st.columns(3)
    actions[0].button(t("Get Started"), type="primary", on_click=go_to, args=("Nucleotide Count",), width="stretch")
    actions[1].button(t("Try for Free"), key="home_try", on_click=go_to, args=("Try Free",), width="stretch")
    actions[2].button(t("Learn More"), key="home_learn", on_click=go_to, args=("Learn More",), width="stretch")
    cols = st.columns(3)
    for col, heading, body in zip(cols,
        ("Sequence analysis", "Compare DNA", "Explore biology"),
        ("Count nucleotides, evaluate GC content and find k-mers.",
         "Compare sequences and perform local or global alignments.",
         "Transcribe, translate and explore simulated gene expression.")):
        col.markdown(f'<div class="bio-feature"><h3>{t(heading)}</h3><p>{t(body)}</p></div>',
                     unsafe_allow_html=True)

def protein_decay(initial_concentration, time_constant, time_points):
    if time_constant <= 0 or initial_concentration < 0:
        raise ValueError("Concentration must be nonnegative and time constant positive.")
    return initial_concentration * np.exp(-np.asarray(time_points) / time_constant)

def random_walk(steps, step_size, seed=11):
    rng = np.random.default_rng(seed)
    return np.concatenate(([0], np.cumsum(rng.choice([-step_size, step_size], size=steps))))

def cluster_expression(expression, n_clusters):
    """Average-link agglomerative clustering for the tiny educational matrix."""
    values = np.asarray(expression, dtype=float)
    if values.ndim != 2 or not 1 <= n_clusters <= len(values) or not np.isfinite(values).all():
        raise ValueError("Provide a finite matrix and a valid number of clusters.")
    distances = np.linalg.norm(values[:, None, :] - values[None, :, :], axis=2)
    groups = [[i] for i in range(len(values))]
    while len(groups) > n_clusters:
        _, a, b = min(
            (float(distances[np.ix_(groups[a], groups[b])].mean()), a, b)
            for a in range(len(groups)) for b in range(a + 1, len(groups))
        )
        groups[a].extend(groups[b])
        groups.pop(b)
    labels = np.zeros(len(values), dtype=int)
    for label, group in enumerate(groups, start=1):
        labels[group] = label
    return labels

def interactive_page():
    st.caption(t("All datasets here are synthetic, reproducible educational demonstrations, not experimental measurements."))
    rng = np.random.default_rng(10)
    # Gene Expression Visualization Section
    st.header(t("Gene Expression Visualization"))
    
    # Select gene to view
    genes = [t("Gene") + " " + letter for letter in "ABCD"]
    selected_gene = st.selectbox(t("Select Gene"), genes)
    
    # Simulate gene expression data (expression levels of genes over time or conditions)
    time_points = [t("Condition") + " " + str(i) for i in range(1,6)]
    data = {
        t("Gene") + " A": rng.random(5) * 10,
        t("Gene") + " B": rng.random(5) * 10,
        t("Gene") + " C": rng.random(5) * 10,
        t("Gene") + " D": rng.random(5) * 10,
    }
    
    df = pd.DataFrame(data, index=time_points)
    
    # Display the selected gene's expression data as a line chart
    st.subheader(t("Expression Across Conditions") + " — " + selected_gene)
    st.line_chart(df[selected_gene])

    # Protein Concentration Visualization Section
    st.header(t("Protein Concentration Over Time"))
    
    # Interactive sliders for protein concentration model
    initial_concentration = st.slider(t("Initial Protein Concentration"), 1, 20, 10)
    decay_rate = st.slider(t("Decay time constant (minutes)"), 1, 100, 50)
    
    # Simulate protein concentration levels over time (exponential decay)
    time_points = np.arange(0, 100, 1)  # Time from 0 to 100 minutes
    protein_concentration = protein_decay(initial_concentration, decay_rate, time_points)
    
    # Display the protein concentration data as a line chart
    st.subheader(t("Protein Concentration vs. Time"))
    st.line_chart(pd.DataFrame(protein_concentration, index=time_points, columns=[t("Concentration")]))

    # Random Walk Simulation for Molecular Diffusion
    st.header(t("Molecular Diffusion Simulation (Random Walk)"))
    
    # Set interactive parameters for the simulation
    steps = st.slider(t("Number of steps"), 10, 500, 100)
    step_size = st.slider(t("Step size (movement per step)"), 1, 10, 2)
    
    # Simulate a random walk (molecule diffusion)
    walk = random_walk(steps, step_size)
    
    # Display the random walk as a line chart
    st.subheader(t("Random Walk Simulation of Molecule Diffusion"))
    st.line_chart(walk)

    # DNA Sequence Base Composition Visualization
    st.header(t("DNA Sequence Base Composition"))
    
    # Input DNA sequence
    dna_sequence = st.text_area(t("Enter DNA Sequence"), "ATGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCGATCGTACG")
    
    # Count base compositions (A, T, C, G)
    try:
        base_composition = get_nucleotide_count(dna_sequence)
    except ValueError as exc:
        base_composition = None
        st.warning(t_error(str(exc)))
    
    # Display the base composition as a bar chart
    st.subheader(t("Base Composition of DNA Sequence"))
    if base_composition is not None:
        st.bar_chart(pd.DataFrame({t("Count"): base_composition}))

    # Gene Clustering Visualization Section
    st.header(t("Simulated Gene Expression Clustering"))
    st.caption(t("Average-link hierarchical clustering of synthetic expression profiles using Euclidean distances. Cluster labels are illustrative, not biological annotations."))
    
    # Adjust number of genes and conditions
    num_genes = st.slider(t("Number of Genes"), 1, 10, 5)
    num_conditions = st.slider(t("Number of Conditions"), 1, 10, 4)
    
    # Simulate gene expression data
    genes = [t("Gene") + f" {i+1}" for i in range(num_genes)]
    conditions = [t("Condition") + f" {i+1}" for i in range(num_conditions)]
    expression_data = np.random.default_rng(12).random((num_genes, num_conditions)) * 10  # Independent, reproducible synthetic data
    
    # Convert the data to a pandas DataFrame for better visualization
    df = pd.DataFrame(expression_data, index=genes, columns=conditions)
    
    # Assign clusters with an actual agglomerative algorithm, not just color formatting.
    cluster_count = st.slider(t("Number of clusters"), 1, num_genes, min(2, num_genes)) if num_genes > 1 else 1
    labels = cluster_expression(expression_data, cluster_count)
    df.insert(0, t("Cluster"), labels)
    df = df.sort_values(t("Cluster"), kind="stable")
    st.subheader(t("Gene Expression Data"))
    st.dataframe(df)
    
    # Highlight high-expression values without coloring the numeric cluster labels.
    st.subheader(t("Gene Expression Color-Coded Table"))
    styled_df = df.style.map(lambda val: 'background-color: yellow; color: black' if val > 8 else '', subset=conditions)
    
    # Display the table with simple coloring (no gradient, just yellow highlighting for high values)
    st.dataframe(styled_df)


def normalize_sequence(sequence, alphabet="ACGT", max_length=MAX_SEQUENCE_LENGTH):
    """Accept lower-case / line-wrapped plain sequences; reject empty and invalid input."""
    sequence = "".join(sequence.split()).upper()
    if not sequence:
        raise ValueError("Enter a nonempty sequence.")
    if len(sequence) > max_length:
        raise ValueError(f"Sequence is too long for this tool (maximum {max_length:,} bases).")
    invalid = set(sequence) - set(alphabet)
    if invalid:
        raise ValueError(f"Enter only {', '.join(alphabet)}. FASTA headers and ambiguous bases are not supported.")
    return sequence

def is_valid_sequence(sequence):
    try:
        normalize_sequence(sequence)
        return True
    except ValueError:
        return False

def get_nucleotide_count(sequence):
    sequence = normalize_sequence(sequence)
    return {base: sequence.count(base) for base in "ATCG"}

def kmer_analysis(sequence, k):
    sequence = normalize_sequence(sequence)
    if not isinstance(k, (int, np.integer)) or not 1 <= k <= len(sequence):
        raise ValueError("k must be a positive whole number no larger than the sequence length.")
    kmers = {}
    for i in range(len(sequence) - k + 1):
        kmer = sequence[i:i + k]
        kmers[kmer] = kmers.get(kmer, 0) + 1
    return kmers

def hamming_distance(seq1, seq2):
    seq1, seq2 = normalize_sequence(seq1), normalize_sequence(seq2)
    if len(seq1) != len(seq2):
        raise ValueError("Sequences must have the same length for Hamming distance.")
    return sum(el1 != el2 for el1, el2 in zip(seq1, seq2))

def find_genes(sequence):
    # Preserve original ATG-to-in-frame-stop approach, using a linear scan per frame
    # and reporting only coordinates to avoid copying overlapping long ORFs.
    sequence = normalize_sequence(sequence)
    stop_codons = {"TAA", "TAG", "TGA"}
    genes = []
    for frame in range(3):
        starts = []
        for i in range(frame, len(sequence) - 2, 3):
            codon = sequence[i:i + 3]
            if codon == "ATG":
                starts.append(i)
            elif codon in stop_codons:
                genes.extend((start + 1, i + 3, frame + 1) for start in starts)
                starts = []
    return sorted(genes)

def reverse_complement(sequence):
    sequence = normalize_sequence(sequence)
    complement = {"A": "T", "T": "A", "C": "G", "G": "C"}
    return "".join(complement[base] for base in reversed(sequence))

def gc_content(sequence):
    sequence = normalize_sequence(sequence)
    gc_count = sequence.count("G") + sequence.count("C")
    return gc_count / len(sequence) * 100

def transcription(sequence, strand="coding"):
    sequence = normalize_sequence(sequence)
    if strand == "template":
        # 5′→3′ template input: RNA is the reverse complement with U replacing T.
        sequence = reverse_complement(sequence)
    elif strand != "coding":
        raise ValueError("Choose coding or template strand.")
    return sequence.replace("T", "U")

def translation(sequence, frame=0):
    sequence = normalize_sequence(sequence, alphabet="ACGU" if "U" in sequence.upper() else "ACGT").replace("U","T")
    if frame not in (0, 1, 2):
        raise ValueError("Reading frame must be 1, 2 or 3.")
    codon_table = {
        'ATA': 'I', 'ATC': 'I', 'ATT': 'I', 'ATG': 'M',
        'ACA': 'T', 'ACC': 'T', 'ACG': 'T', 'ACT': 'T',
        'AAC': 'N', 'AAT': 'N', 'AAA': 'K', 'AAG': 'K',
        'AGC': 'S', 'AGT': 'S', 'AGA': 'R', 'AGG': 'R',
        'CTA': 'L', 'CTC': 'L', 'CTG': 'L', 'CTT': 'L',
        'CCA': 'P', 'CCC': 'P', 'CCG': 'P', 'CCT': 'P',
        'CAC': 'H', 'CAT': 'H', 'CAA': 'Q', 'CAG': 'Q',
        'CGA': 'R', 'CGC': 'R', 'CGG': 'R', 'CGT': 'R',
        'GTA': 'V', 'GTC': 'V', 'GTG': 'V', 'GTT': 'V',
        'GCA': 'A', 'GCC': 'A', 'GCG': 'A', 'GCT': 'A',
        'GAC': 'D', 'GAT': 'D', 'GAA': 'E', 'GAG': 'E',
        'GGA': 'G', 'GGC': 'G', 'GGG': 'G', 'GGT': 'G',
        'TCA': 'S', 'TCC': 'S', 'TCG': 'S', 'TCT': 'S',
        'TTC': 'F', 'TTT': 'F', 'TTA': 'L', 'TTG': 'L',
        'TAC': 'Y', 'TAT': 'Y', 'TAA': '*', 'TAG': '*',
        'TGC': 'C', 'TGT': 'C', 'TGA': '*', 'TGG': 'W',
    }
    # Translate complete codons only; * marks a stop.
    return "".join(codon_table[sequence[i:i+3]] for i in range(frame, len(sequence)-2, 3))

def sequence_alignment(seq1, seq2):
    # This is a heuristic similarity score, not a biological alignment.
    seq1 = normalize_sequence(seq1, max_length=MAX_ALIGNMENT_LENGTH)
    seq2 = normalize_sequence(seq2, max_length=MAX_ALIGNMENT_LENGTH)
    # SequenceMatcher can depend on argument order. Average both directions.
    forward = SequenceMatcher(None, seq1, seq2, autojunk=False).ratio()
    backward = SequenceMatcher(None, seq2, seq1, autojunk=False).ratio()
    return (forward + backward) * 50

def align_sequences(seq1, seq2, mode):
    seq1 = normalize_sequence(seq1, max_length=MAX_ALIGNMENT_LENGTH)
    seq2 = normalize_sequence(seq2, max_length=MAX_ALIGNMENT_LENGTH)
    aligner = PairwiseAligner()
    aligner.mode = mode
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -2
    aligner.extend_gap_score = -0.5
    alignments = aligner.align(seq1, seq2)
    # Request the first optimal alignment only; do not enumerate all possible ties.
    try:
        alignment = next(iter(alignments))
    except StopIteration:
        return None
    if mode == "local" and alignment.score <= 0:
        return None
    return alignment

def global_alignment(seq1, seq2):
    return align_sequences(seq1, seq2, "global")

def local_alignment(seq1, seq2):
    return align_sequences(seq1, seq2, "local")

# Public nucleotide sequence workspace. Uploaded sequences stay in the current session.
MAX_FASTA_BYTES = 2 * 1024 * 1024
MAX_FASTA_RECORDS = 100
MAX_FASTA_TOTAL = 500_000
IUPAC_NUCLEOTIDES = frozenset("ACGTURYSWKMBDHVN")
SAMPLE_FASTA = b">example_1 synthetic DNA\nATGAAATAG\n>example_2 synthetic DNA\nATGACATAG\n"
NCBI_EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
NCBI_EXAMPLE = "NM_000518.5"
PAIR_TOOLS = {"Hamming Distance", "Sequence Alignment", "Global Alignment", "Local Alignment"}
REPORT_NAMES = {"Sequence Alignment": "Sequence Alignment — similarity"}

def parse_fasta(data, source="Uploaded FASTA", detail=""):
    """Read bounded, multiline, nucleotide FASTA without losing ambiguous symbols."""
    if not isinstance(data, bytes) or not 0 < len(data) <= MAX_FASTA_BYTES:
        raise ValueError("Choose a nonempty FASTA file of at most 2 MB.")
    try:
        raw = data.decode("utf-8-sig")
    except UnicodeDecodeError:
        raise ValueError("FASTA must be UTF-8 text.") from None
    records = []
    header = None
    pieces = []
    length = total = 0

    def finish():
        nonlocal total
        if header is None:
            return
        if not pieces:
            raise ValueError("Every FASTA header must have a sequence.")
        sequence = "".join(pieces)
        if "T" in sequence and "U" in sequence:
            raise ValueError("A nucleotide record cannot mix T and U.")
        total += len(sequence)
        if len(records) >= MAX_FASTA_RECORDS or total > MAX_FASTA_TOTAL:
            raise ValueError("Limit: 100 records and 500,000 total bases.")
        records.append({"id": header.split()[0], "header": header, "sequence": sequence,
                        "source": source, "detail": detail})

    for line in raw.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            finish()
            header = line[1:].strip()
            if not header or len(header) > 512 or any(not c.isprintable() for c in header):
                raise ValueError("FASTA headers must contain 1–512 printable characters.")
            pieces = []
            length = 0
        else:
            if header is None:
                raise ValueError("FASTA records must begin with a > header.")
            seq = "".join(line.split()).upper()
            if not seq or not set(seq) <= IUPAC_NUCLEOTIDES:
                raise ValueError("Use nucleotide FASTA (IUPAC bases only; no gaps or protein sequences).")
            length += len(seq)
            if length > MAX_SEQUENCE_LENGTH:
                raise ValueError("Limit: 100,000 bases per record. Select a smaller region.")
            pieces.append(seq)
    finish()
    if not records:
        raise ValueError("No FASTA records found.")
    return records

def make_fasta(records):
    return "".join(">" + r["header"] + "\n" +
                   "\n".join(r["sequence"][i:i+70] for i in range(0,len(r["sequence"]),70)) + "\n"
                   for r in records)

def summarize_record(record):
    seq = record["sequence"]
    counts = {base: seq.count(base) for base in "ACGTU"}
    known = sum(counts.values())
    return {"Record": record["id"], "Source": record["source"], "Length (nt)": len(seq),
            **counts, "Ambiguous bases": len(seq)-known,
            "GC (%) among known bases": round(100*(counts["G"]+counts["C"])/known, 4) if known else None}

def safe_csv(table):
    # Prevent spreadsheet formula injection via arbitrary FASTA headers.
    sanitized = table.copy()
    for name in sanitized.columns:
        if sanitized[name].dtype == object or str(sanitized[name].dtype).startswith("str"):
            sanitized[name] = sanitized[name].map(
                lambda x: "'" + x if isinstance(x,str) and (x.startswith(("\t","\r","\n")) or x.lstrip().startswith(("=", "+", "-", "@"))) else x)
    return sanitized.to_csv(index=False).encode("utf-8-sig")

def localized_summary(records, language):
    rows = [summarize_record(record) for record in records]
    for row in rows:
        row["Source"] = translate_text(row["Source"], language)
    return pd.DataFrame(rows).rename(columns=lambda col: translate_text(col,language))

def ncbi_accession(value):
    accession = value.strip().upper()
    if not re.fullmatch(r"[A-Z][A-Z0-9_]{1,29}(?:\.\d{1,6})?",accession) or not re.search(r"\d",accession.split(".")[0]):
        raise ValueError("Enter one NCBI nucleotide accession, e.g. NM_000518.5.")
    return accession

def get_ncbi_email():
    email = os.environ.get("NCBI_EMAIL", "").strip()
    if not email:
        try:
            email = str(st.secrets.get("NCBI_EMAIL","")).strip()
        except (FileNotFoundError, KeyError):
            pass
    return email if is_valid_email(email) else ""

@st.cache_resource(show_spinner=False)
def ncbi_rate_state():
    # This resource is shared among sessions in the current process.
    return {"lock": threading.Lock(), "last": float("-inf")}

def wait_ncbi_rate():
    state = ncbi_rate_state()
    with state["lock"]:
        delay = 0.5 - (time.monotonic() - state["last"])
        if delay > 0:
            time.sleep(delay)
        state["last"] = time.monotonic()

def ncbi_request_url(accession, email, start=None, stop=None):
    accession = ncbi_accession(accession)
    if not is_valid_email(email):
        raise ValueError("NCBI retrieval needs a valid developer contact email in app settings.")
    params = {"db":"nuccore", "id":accession, "rettype":"fasta", "retmode":"text",
              "tool":"bioinformatics_sequence_workspace", "email":email}
    if start is not None or stop is not None:
        if not isinstance(start,int) or not isinstance(stop,int) or not (1 <= start <= stop <= 10**12) or stop-start+1 > MAX_SEQUENCE_LENGTH:
            raise ValueError("Choose a valid 1-based region of at most 100,000 bases.")
        params.update(seq_start=start,seq_stop=stop,strand=1)
    return NCBI_EFETCH + "?" + urlencode(params)

def retrieve_ncbi(accession, email, start=None, stop=None):
    """Fetch exactly one public nucleotide record and bound bandwidth/latency."""
    accession = ncbi_accession(accession)
    url = ncbi_request_url(accession,email,start,stop)
    wait_ncbi_rate()
    try:
        request = Request(url, headers={"User-Agent":"BioinformaticsSequenceWorkspace/1.0",
                                        "Accept":"text/plain", "Accept-Encoding":"identity"})
        with urlopen(request,timeout=15) as response:
            data = response.read(MAX_FASTA_BYTES+1)
    except HTTPError as exc:
        if exc.code == 429:
            raise ValueError("NCBI is rate limiting requests. Try again later.") from None
        if exc.code in (400,404):
            raise ValueError("NCBI could not find this accession or region.") from None
        raise ValueError("NCBI is temporarily unavailable. Try again later.") from None
    except (URLError, TimeoutError, OSError, http.client.HTTPException):
        raise ValueError("NCBI could not be reached. Check your connection or try again later.") from None
    if len(data) > MAX_FASTA_BYTES:
        raise ValueError("Limit: 100,000 bases per record. Select a smaller region.")
    if not data.lstrip().startswith(b">"):
        raise ValueError("NCBI did not return a valid FASTA record. Check the accession and region.")
    detail = accession if start is None else f"{accession}:{start}–{stop}"
    records = parse_fasta(data,"NCBI",detail)
    if len(records) != 1:
        raise ValueError("NCBI did not return a single nucleotide record.")
    if start is not None and len(records[0]["sequence"]) != stop-start+1:
        raise ValueError("NCBI did not return the full requested region. Check the coordinates.")
    records[0]["url"] = "https://www.ncbi.nlm.nih.gov/nuccore/" + accession
    records[0]["retrieved"] = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    return records[0]

@st.cache_data(ttl=3600, max_entries=64, show_spinner=False)
def cached_ncbi(accession,email,start,stop):
    # Only public NCBI records are cached; user's uploaded FASTA is never cached.
    return retrieve_ncbi(accession,email,start,stop)

def set_workspace_records(records):
    if len(records) > MAX_FASTA_RECORDS or sum(len(r["sequence"]) for r in records) > MAX_FASTA_TOTAL:
        raise ValueError("Limit: 100 records and 500,000 total bases.")
    st.session_state["workspace_records"] = records
    for key in ("workspace_first","workspace_second"):
        st.session_state.pop(key,None)

def workspace_plan(page, first, second=None):
    selected = [first] if page not in PAIR_TOOLS else [first,second]
    if any(r is None for r in selected):
        raise ValueError("Choose two records for this tool.")
    seqs = [r["sequence"] for r in selected]
    for seq in seqs:
        # Ambiguous bases are summarized but never silently substituted or removed.
        alphabet = "ACGU" if page == "Translation" and "U" in seq else "ACGT"
        if not set(seq) <= set(alphabet):
            raise ValueError("This tool requires unambiguous DNA; Translation also accepts unambiguous RNA.")
        if page in {"Sequence Alignment","Global Alignment","Local Alignment"} and len(seq)>MAX_ALIGNMENT_LENGTH:
            raise ValueError("Alignment tools accept at most 2,000 bases per sequence.")
    if page == "Hamming Distance" and len(seqs[0]) != len(seqs[1]):
        raise ValueError("Sequences must have the same length for Hamming distance.")
    keys = [k for k in TOOL_EXAMPLES[page] if isinstance(TOOL_EXAMPLES[page][k],str)]
    values = dict(zip(keys,seqs))
    if page == "K-mer Analysis":
        values["kmer_k"] = min(3,len(seqs[0]))
    if page == "Translation":
        values["translation_frame"] = 1
    if page == "Transcription":
        values["strand_choice"] = "Coding strand"
    provenance = {key:dict(record) for key,record in zip(keys,selected)}
    return values, provenance

def open_workspace_analysis(page, values, provenance):
    st.session_state["pending_workspace"] = (page,values,provenance)
    go_to(page)

def source_text(record, language):
    tr = lambda x: translate_text(x,language)
    if not record:
        return tr("Manual input")
    parts = [tr(record["source"]),record["header"]]
    if record.get("detail"):
        parts.append(record["detail"])
    if record.get("url"):
        parts.append(record["url"])
    if record.get("retrieved"):
        parts.append(record["retrieved"])
    return " | ".join(parts)

def analysis_report(page, inputs, result, parameters=None, provenance=None, language="English", generated=None):
    """Create an escaped, self-contained, printable report; contains no active code."""
    tr = lambda x: translate_text(x,language)
    esc = lambda x: html.escape(str(x),quote=True)
    title = tr(REPORT_NAMES.get(page,page))
    stamp = generated or datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    lang_code = {"English":"en","Spanish":"es","French":"fr","German":"de","Gujarati":"gu",
                 "Hindi":"hi","Chinese":"zh","Japanese":"ja"}.get(language,"en")
    parts = [f'<!doctype html><html lang="{lang_code}"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">',
             f"<title>{esc(title)}</title>",
             """<style>body{font-family:system-ui,sans-serif;color:#111;background:#fff;max-width:960px;margin:0 auto;padding:32px;line-height:1.5}header{border-bottom:4px solid #176a54;padding-bottom:18px}h1{margin:0;color:#104c3c}h2{color:#104c3c;margin-top:30px}p{overflow-wrap:anywhere}small{color:#475569}pre{white-space:pre-wrap;overflow-wrap:anywhere;background:#f1f5f9;padding:14px;border-radius:6px;font-family:monospace;word-break:break-all}table{border-collapse:collapse;width:100%;font-size:14px;overflow-wrap:anywhere}th,td{padding:8px;border:1px solid #cbd5e1;text-align:left}th{background:#dcefe7}tr:nth-child(even){background:#f8fafc}footer{border-top:1px solid #cbd5e1;margin-top:24px;padding-top:12px;color:#475569}@media print{body{padding:0}pre{break-inside:auto}thead{display:table-header-group}tr{break-inside:avoid}}</style></head><body>""",
             f"<header><small>{esc(tr('Bioinformatics Tool'))} · {esc(stamp)}</small><h1>{esc(title)}</h1><p>{esc(tr('Analysis report'))}</p></header>"]
    if parameters:
        parts.append(f"<h2>{esc(tr('Parameters'))}</h2><ul>")
        for name,value in parameters.items():
            parts.append(f"<li><b>{esc(tr(name))}:</b> {esc(tr(value))}</li>")
        parts.append("</ul>")
    parts.append(f"<h2>{esc(tr('Results'))}</h2>")
    if isinstance(result,pd.DataFrame):
        parts.append(result.to_html(index=False,escape=True,border=0,na_rep="—"))
    else:
        parts.append(f"<pre>{esc(result)}</pre>")
    if inputs:
        parts.append(f"<h2>{esc(tr('Input sequences'))}</h2>")
    provenance = provenance or {}
    for i,(key,sequence) in enumerate(inputs.items(),1):
        normalized = "".join(sequence.split()).upper()
        record = provenance.get(key)
        if record and normalized != record["sequence"]:
            record = None   # An edited sequence must never falsely inherit an accession.
        parts.append(f"<h3>{esc(tr('Sequence'))} {i} · {len(normalized):,} nt</h3>")
        parts.append(f"<p><b>{esc(tr('Source'))}:</b> {esc(source_text(record,language))}</p>")
        digest = hashlib.sha256(normalized.encode()).hexdigest()
        parts.append(f"<small>SHA-256: {digest}</small><pre>{esc(normalized)}</pre>")
    if page in TOOL_HELP:
        parts.append(f"<h2>{esc(tr('Method'))}</h2><p>{esc(tr(TOOL_HELP[page]))}</p>")
    parts.append(f"<footer>{esc(tr('Use only public or synthetic sequences. This is an educational demo. Verify results independently.'))}</footer></body></html>")
    return "".join(parts).encode("utf-8")

def report_button(page, inputs, result, parameters=None, provenance=None):
    if provenance is None:
        provenance = st.session_state.get("analysis_provenance",{})
    payload = analysis_report(page,inputs,result,parameters,provenance,current_language())
    filename = re.sub(r"[^a-zA-Z0-9]+","_",page).lower() + "_report.html"
    st.download_button(t("Download analysis report"),payload,filename,"text/html",
                       key="report_"+page,on_click="ignore",width="stretch")

def sequence_workspace():
    st.title(t("Sequence Workspace"))
    st.write(t("Import nucleotide FASTA, fetch public NCBI records, and send sequences to any compatible analysis tool."))
    st.caption(t("Only use public or synthetic sequences. Uploaded data is kept in this session, not in the app database."))
    upload_tab, ncbi_tab = st.tabs([t("Upload FASTA"), t("Fetch from NCBI")])
    with upload_tab:
        uploaded = st.file_uploader(t("Choose a nucleotide FASTA file"),
                                    type=["fasta","fa","fna","fas","txt"],key="workspace_upload",max_upload_size=2)
        st.caption(t("Limit: 2 MB, 100 records, 100,000 bases per record, 500,000 bases total."))
        if st.button(t("Import FASTA"),key="workspace_import",disabled=uploaded is None,type="primary"):
            try:
                set_workspace_records(parse_fasta(uploaded.getvalue(),"Uploaded FASTA",uploaded.name))
                st.success(t("Records imported."))
            except ValueError as exc:
                st.error(t(str(exc)))
        st.download_button(t("Download sample FASTA"),SAMPLE_FASTA,"sample.fasta","text/plain",key="workspace_sample_download",on_click="ignore")
        if st.button(t("Load sample FASTA"),key="workspace_sample"):
            set_workspace_records(parse_fasta(SAMPLE_FASTA,"Synthetic sample"))
            st.success(t("Records imported."))
    with ncbi_tab:
        st.caption(t("Enter an accession from the NCBI Nucleotide database. Fetching adds the record to your workspace."))
        accession = st.text_input(t("NCBI accession"),NCBI_EXAMPLE,key="workspace_accession")
        region = st.checkbox(t("Limit to a nucleotide coordinate range"),key="workspace_region")
        start = stop = None
        if region:
            a,b = st.columns(2)
            start = int(a.number_input(t("Start (1-based)"),min_value=1,value=1,step=1,max_value=10**12,key="workspace_start"))
            stop = int(b.number_input(t("End (inclusive)"),min_value=1,value=100,step=1,max_value=10**12,key="workspace_stop"))
        email = get_ncbi_email()
        if not email:
            st.info(t("Live NCBI retrieval requires the app owner to configure NCBI_EMAIL in Streamlit secrets. No API key is needed."))
        if st.button(t("Fetch sequence"),key="workspace_fetch",type="primary"):
            try:
                with st.spinner(t("Retrieving sequence from NCBI…")):
                    record = cached_ncbi(ncbi_accession(accession),email,start,stop)
                existing = st.session_state.get("workspace_records",[])
                # Fetching the same record/region again replaces it, not duplicates it.
                records = [r for r in existing if not (r["source"]=="NCBI" and r["detail"]==record["detail"])] + [record]
                set_workspace_records(records)
                st.success(t("Records imported."))
            except ValueError as exc:
                st.error(t(str(exc)))
        try:
            valid_accession = ncbi_accession(accession)
        except ValueError:
            valid_accession = None
        if valid_accession:
            st.link_button(t("View record on NCBI"),"https://www.ncbi.nlm.nih.gov/nuccore/"+valid_accession)
        st.link_button(t("NCBI Nucleotide"),"https://www.ncbi.nlm.nih.gov/nuccore/")
        st.link_button(t("NCBI E-utilities documentation"),"https://www.ncbi.nlm.nih.gov/books/NBK25499/")
    records = st.session_state.get("workspace_records",[])
    if not records:
        st.info(t("Import a FASTA file, load the sample, or retrieve a public NCBI record to get started."))
        return
    st.divider()
    if st.button(t("Clear workspace"),key="workspace_clear"):
        set_workspace_records([])
        st.session_state.pop("analysis_provenance",None)
        st.session_state.pop("pending_workspace",None)
        st.rerun()
    st.subheader(t("Imported records"))
    summary = localized_summary(records,current_language())
    st.dataframe(summary,hide_index=True,width="stretch")
    st.caption(t("GC percentage excludes ambiguous bases from the denominator; a missing value means no known bases."))
    st.download_button(t("Download summary CSV"),safe_csv(summary),"sequence_summary.csv","text/csv",
                       key="workspace_summary_download",on_click="ignore")
    st.download_button(t("Download all records as FASTA"),make_fasta(records).encode(),"sequences.fasta","text/plain",
                       key="workspace_fasta_download",on_click="ignore")
    first = st.selectbox(t("Choose a record"),range(len(records)),key="workspace_first",
                         format_func=lambda i:f"{i+1}. {records[i]['id']} ({len(records[i]['sequence']):,} nt)")
    record = records[first]
    st.text(source_text(record,current_language()))
    if record.get("url"):
        st.link_button(t("View original source"),record["url"],key="workspace_original")
    st.code(record["sequence"][:300]+("…" if len(record["sequence"])>300 else ""),language=None,wrap_lines=True)
    st.caption(t("Preview: first 300 bases."))
    report_button("Sequence Workspace",{"selected":record["sequence"]},localized_summary([record],current_language()),
                  provenance={"selected":record},parameters={"Method":"GC percentage excludes ambiguous bases from the denominator; a missing value means no known bases."})
    st.subheader(t("Analyze selected records"))
    tool = st.selectbox(t("Choose a tool"),list(TOOL_EXAMPLES),format_func=label_formatter(),key="workspace_tool")
    second = None
    if tool in PAIR_TOOLS:
        other = st.selectbox(t("Choose a second record"),range(len(records)),index=min(1,len(records)-1),key="workspace_second",
                             format_func=lambda i:f"{i+1}. {records[i]['id']} ({len(records[i]['sequence']):,} nt)")
        second = records[other]
    try:
        values,provenance = workspace_plan(tool,record,second)
    except ValueError as exc:
        st.warning(t(str(exc)))
        values,provenance = None,None
    st.button(t("Open analysis"),key="workspace_analyze",type="primary",disabled=values is None,
              on_click=open_workspace_analysis,args=(tool,values,provenance))


def title_page():
    apply_background_color("#D6EAF8")
    homepage()
    display_image()

def about_us_page():
    apply_background_color("#F4ECF7")
    st.title(t("About Us"))
    st.write(t("This educational bioinformatics project helps students explore DNA sequence analysis and comparisons."))
    display_image1()
    st.button(t("Contact"), on_click=go_to, args=("Contact Us",))

def nucleotide_count_page():
    apply_background_color("#FFC0CB")
    st.header(t("Nucleotide Count"))
    st.button(t("Sequence Workspace"),key="workspace_link_Nucleotide Count",on_click=go_to,args=("Sequence Workspace",))
    sequence = st.text_area(t("Enter a DNA sequence:"), key="nucleotide_input")
    if sequence:
        try:
            counts = get_nucleotide_count(sequence)
            cols = st.columns(4)
            for col, (base, count) in zip(cols, counts.items()):
                col.metric(base, count)
            st.bar_chart(pd.DataFrame({t("Count"): counts}))
            report_button("Nucleotide Count",{"nucleotide_input":sequence},pd.DataFrame(list(counts.items()),columns=[t("Base"),t("Count")]))
        except ValueError as exc:
            st.error(t_error(str(exc)))
    display_image2()

def kmer_analysis_page():
    apply_background_color("#008000")
    st.header(t("K-mer Analysis"))
    st.button(t("Sequence Workspace"),key="workspace_link_K-mer Analysis",on_click=go_to,args=("Sequence Workspace",))
    sequence = st.text_area(t("Enter a DNA sequence:"), key="kmer_input")
    k = st.number_input(t("Enter the value of k:"), min_value=1, max_value=100, value=st.session_state.get("kmer_k", 3), step=1, key="kmer_k")
    if sequence:
        try:
            kmers = kmer_analysis(sequence, int(k))
            table = pd.DataFrame(kmers.items(), columns=[t("K-mer"), t("Count")]).sort_values(t("Count"), ascending=False)
            st.dataframe(table, hide_index=True, width="stretch")
            st.download_button(t("Download k-mer counts"), table.to_csv(index=False), "kmers.csv", "text/csv")
            report_button("K-mer Analysis",{"kmer_input":sequence},table,{"k":int(k)})
        except ValueError as exc:
            st.error(t_error(str(exc)))
    display_image3()

def gene_finding_page():
    apply_background_color("#00FF00")
    st.header(t("Gene Finding"))
    st.button(t("Sequence Workspace"),key="workspace_link_Gene Finding",on_click=go_to,args=("Sequence Workspace",))
    st.caption(t("Candidate open reading frames on the provided 5′→3′ strand only; not confirmed genes. Coordinates are 1-based and inclusive."))
    sequence = st.text_area(t("Enter a DNA sequence:"), key="gene_input")
    if sequence:
        try:
            genes = find_genes(sequence)
            if genes:
                df = pd.DataFrame(genes, columns=[t("Start"), t("Stop (inclusive)"), t("Frame")])
                df[t("Length (nt)")] = df[t("Stop (inclusive)")] - df[t("Start")] + 1
                st.dataframe(df, hide_index=True, width="stretch")
                selected = st.selectbox(t("Inspect candidate ORF"), range(len(genes)),
                                        format_func=lambda idx: f"ORF {idx + 1}: {genes[idx][0]}–{genes[idx][1]}")
                start, end, _ = genes[selected]
                candidate = normalize_sequence(sequence)[start - 1:end]
                st.code(candidate, language=None)
                result = df
            else:
                result = t("No complete ATG-to-stop open reading frames were found.")
                st.info(result)
            report_button("Gene Finding",{"gene_input":sequence},result,
                          {"Method":"Candidate open reading frames on the provided 5′→3′ strand only; not confirmed genes. Coordinates are 1-based and inclusive."})
        except ValueError as exc:
            st.error(t_error(str(exc)))
    display_image4()

def hamming_distance_page():
    apply_background_color("#D3D3D3")
    st.header(t("Hamming Distance"))
    st.button(t("Sequence Workspace"),key="workspace_link_Hamming Distance",on_click=go_to,args=("Sequence Workspace",))
    seq1 = st.text_area(t("Enter a DNA sequence:"), key="hamming_seq1")
    seq2 = st.text_area(t("Enter another DNA sequence:"), key="hamming_seq2")
    if seq1 and seq2:
        try:
            distance = hamming_distance(seq1,seq2)
            st.metric(t("Hamming Distance"),distance)
            report_button("Hamming Distance",{"hamming_seq1":seq1,"hamming_seq2":seq2},f'{t("Hamming Distance")}: {distance}')
        except ValueError as exc:
            st.error(t_error(str(exc)))
    display_image5()

def reverse_complement_page():
    apply_background_color("#FFD700")
    st.header(t("Reverse Complement"))
    st.button(t("Sequence Workspace"),key="workspace_link_Reverse Complement",on_click=go_to,args=("Sequence Workspace",))
    sequence = st.text_area(t("Enter a DNA sequence (5′→3′):"), key="reverse_input")
    if sequence:
        try:
            result = reverse_complement(sequence)
            st.code(result, language=None)
            report_button("Reverse Complement",{"reverse_input":sequence},result)
        except ValueError as exc:
            st.error(t_error(str(exc)))
    display_image6()

def gc_content_page():
    apply_background_color("#A52A2A")
    st.header(t("GC Content"))
    st.button(t("Sequence Workspace"),key="workspace_link_GC Content",on_click=go_to,args=("Sequence Workspace",))
    sequence = st.text_area(t("Enter a DNA sequence:"), key="gc_input")
    if sequence:
        try:
            percent = f"{gc_content(sequence):.2f}%"
            st.metric(t("GC Content"),percent)
            report_button("GC Content",{"gc_input":sequence},f'{t("GC Content")}: {percent}')
        except ValueError as exc:
            st.error(t_error(str(exc)))
    display_image7()

def transcription_page():
    apply_background_color("#FFA500")
    st.header(t("Transcription"))
    st.button(t("Sequence Workspace"),key="workspace_link_Transcription",on_click=go_to,args=("Sequence Workspace",))
    strand = st.radio(t("Input strand (written 5′→3′)"), ["Coding strand", "Template strand"], format_func=label_formatter(), key="strand_choice")
    sequence = st.text_area(t("Enter a DNA sequence:"), key="transcription_input")
    if sequence:
        try:
            st.write(t("RNA sequence (5′→3′)"))
            result = transcription(sequence, "coding" if strand == "Coding strand" else "template")
            st.code(result, language=None)
            report_button("Transcription",{"transcription_input":sequence},result,{"Input strand (written 5′→3′)":strand})
        except ValueError as exc:
            st.error(t_error(str(exc)))
    display_image8()

def translation_page():
    apply_background_color("#FAD7A0")
    st.header(t("Translation"))
    st.button(t("Sequence Workspace"),key="workspace_link_Translation",on_click=go_to,args=("Sequence Workspace",))
    st.caption(t("Enter coding DNA or RNA in the 5′→3′ direction. * denotes a stop codon. Translation is a frame-wise codon display, not protein prediction."))
    sequence = st.text_area(t("Enter a DNA or RNA sequence:"), key="translation_input")
    frame = st.selectbox(t("Reading frame"), [1, 2, 3], key="translation_frame")
    if sequence:
        try:
            protein = translation(sequence, frame - 1)
            if not protein:
                st.warning(t("There is no complete codon in this frame."))
            else:
                st.code(protein, language=None)
            remaining = len("".join(sequence.split())) - (frame - 1)
            result = protein if protein else t("There is no complete codon in this frame.")
            if remaining > 0 and remaining % 3:
                st.caption(t("Trailing incomplete codon ignored."))
                result += "\n"+t("Trailing incomplete codon ignored.")
            report_button("Translation",{"translation_input":sequence},result,{"Reading frame":frame,
                          "Method":"Enter coding DNA or RNA in the 5′→3′ direction. * denotes a stop codon. Translation is a frame-wise codon display, not protein prediction."})
        except ValueError as exc:
            st.error(t_error(str(exc)))
    display_image9()

def sequence_alignment_page():
    apply_background_color("#808000")
    st.header(t("Sequence Alignment — similarity"))
    st.button(t("Sequence Workspace"),key="workspace_link_Sequence Alignment — similarity",on_click=go_to,args=("Sequence Workspace",))
    st.caption(t("Heuristic matching-block similarity, averaged in both directions. It is not percent sequence identity; use Global or Local Alignment for scored biological alignments."))
    seq1 = st.text_area(t("Enter a DNA sequence:"), key="similarity_seq1")
    seq2 = st.text_area(t("Enter another DNA sequence:"), key="similarity_seq2")
    if seq1 and seq2:
        try:
            percent = f"{sequence_alignment(seq1,seq2):.2f}%"
            st.metric(t("Sequence similarity ratio"),percent)
            report_button("Sequence Alignment",{"similarity_seq1":seq1,"similarity_seq2":seq2},
                          f'{t("Sequence similarity ratio")}: {percent}',
                          {"Method":"Heuristic matching-block similarity, averaged in both directions. It is not percent sequence identity; use Global or Local Alignment for scored biological alignments."})
        except ValueError as exc:
            st.error(t_error(str(exc)))
    display_image10()

def alignment_page(mode):
    st.header(t("Global Sequence Alignment" if mode == "global" else "Local Sequence Alignment"))
    st.button(t("Sequence Workspace"),key="workspace_link_"+mode,on_click=go_to,args=("Sequence Workspace",))
    st.caption(t("Match +2, mismatch −1, gap open −2, gap extension −0.5. Shows one optimal alignment. Limit: 2,000 bases per input."))
    seq1 = st.text_area(t("Enter a DNA sequence:"), key=mode+"_seq1")
    seq2 = st.text_area(t("Enter another DNA sequence:"), key=mode+"_seq2")
    if seq1 and seq2:
        try:
            result = align_sequences(seq1, seq2, mode)
            if result is None:
                output = t("No positive-scoring local alignment was found.")
                st.info(output)
            else:
                st.metric(t("Alignment score"), f"{result.score:g}")
                st.code(str(result), language=None)
                output = f'{t("Alignment score")}: {result.score:g}\n{result}'
            report_button("Global Alignment" if mode=="global" else "Local Alignment",
                          {mode+"_seq1":seq1,mode+"_seq2":seq2},output,
                          {"Method":"Match +2, mismatch −1, gap open −2, gap extension −0.5. Shows one optimal alignment. Limit: 2,000 bases per input."})
        except ValueError as exc:
            st.error(t_error(str(exc)))

def global_alignment_page():
    apply_background_color("#E0FFFF")
    alignment_page("global")
    display_image11()

def local_alignment_page():
    apply_background_color("#FFDEAD")
    alignment_page("local")
    display_image12()

def testimonials_page():
    apply_background_color("#1656AD")
    st.title(t("Testimonials & Case Studies"))
    st.info(t("No verified user testimonials or published case studies have been supplied."))
    st.write(t("Example applications: comparing DNA fragments, counting k-mers, and exploring nucleotide composition."))
    display_image13()

def certifications_page():
    apply_background_color("#401E12")
    st.title(t("Certifications & Partnerships"))
    st.info(t("No certifications or partnerships have been verified for this educational project."))
    display_image14()

def faqs_page():
    apply_background_color("#F0CB07")
    st.title(t("FAQs"))
    for line in ("All educational tools are free to use without an account.",
                 "The tools accept short DNA sequences, not whole genomes.",
                 "Use only public or synthetic sequences. This is an educational demo."):
        st.write(t(line))
    display_image15()

def security_page():
    apply_background_color("#808080")
    st.title(t("Security"))
    for line in ("Demo passwords are salted and hashed; local storage uses parameterized queries.",
                 "This demo is not audited or intended for sensitive or clinical data.",
                 "Transport security and backups depend on deployment."):
        st.write(t(line))
    display_image16()

def privacy_policy():
    apply_background_color("#00B496")
    st.title(t("Privacy"))
    for line in ("Sequence analysis is processed by the server and is not intentionally saved.",
                 "Accounts, feedback and subscriptions are stored locally; no external email or analytics is connected.",
                 "The app operator and hosting provider may access stored information or logs.",
                 "Use only public or synthetic sequences. This is an educational demo."):
        st.write(t(line))
    display_image17()

def terms_of_service():
    apply_background_color("#3C20A3")
    st.title(t("Terms of Use"))
    st.write(t("Use only public or synthetic sequences. This is an educational demo. Verify results independently."))
    display_image18()

PAGES = {
    "Title Page": title_page, "Nucleotide Count": nucleotide_count_page,
    "K-mer Analysis": kmer_analysis_page, "Gene Finding": gene_finding_page,
    "Hamming Distance": hamming_distance_page, "Reverse Complement": reverse_complement_page,
    "GC Content": gc_content_page, "Transcription": transcription_page,
    "Translation": translation_page, "Sequence Alignment": sequence_alignment_page,
    "Global Alignment": global_alignment_page, "Local Alignment": local_alignment_page,
    "Interactive Page": interactive_page, "Chatbot": chatbot, "About Us": about_us_page,
    "Testimonials Page": testimonials_page, "Certifications Page": certifications_page,
    "FAQs Page": faqs_page, "Security Page": security_page, "Privacy Policy": privacy_policy,
    "Terms of Service": terms_of_service, "Contact Us": contact_page, "Feedback": feedback_page,
    "Newsletter": newsletter_page, "UNSUBSCRIBE HERE": unsubscribe_page, "Lead Magnet": lead_magnet,
    "Downloadable Content": downloadable_content, "Signup Page": signup_page,
    "Learn More": learn_more_page, "Try Free": try_free_page,
    "Sequence Workspace": sequence_workspace,
}

def main():
    st.set_page_config(page_title="Bioinformatics Tool", page_icon="🧬", layout="wide")
    if "page_choice" not in st.session_state:
        st.session_state["page_choice"] = "Title Page"
    st.sidebar.selectbox("Language / भाषा / 语言", list(LANGUAGE_NAMES), key="selected_language",
                         format_func=lambda name: LANGUAGE_NAMES[name])
    st.sidebar.title(t("Bioinformatics Tool"))
    st.sidebar.caption(t("Choose a language for the entire interface."))
    search_bar(PAGES)
    top_navigation()
    page = st.sidebar.radio(t("Select a page:"), list(PAGES), key="page_choice", format_func=label_formatter())
    with st.sidebar.expander(t("Accessibility Settings")):
        contrast = st.checkbox(t("Enable High Contrast Mode"), key="high_contrast_mode")
        if st.checkbox(t("Enable Larger Text"), key="large_text_mode"):
            st.markdown(large_text_css(), unsafe_allow_html=True)
        if st.checkbox(t("Enable Grayscale Mode"), key="grayscale_mode"):
            st.markdown(gray_scale_css(), unsafe_allow_html=True)
    st.markdown(page_color_css("#FFFFFF" if contrast else PAGE_COLORS.get(page, "#F8D7DA")), unsafe_allow_html=True)
    authentication_sidebar()
    if st.session_state.get("pending_example") == page:
        for key, value in TOOL_EXAMPLES[page].items():
            st.session_state[key] = value
            if isinstance(value,str):
                st.session_state.setdefault("analysis_provenance",{})[key] = {
                    "sequence":value, "header":page, "source":"Synthetic sample", "detail":""}
            else:
                st.session_state.setdefault("analysis_provenance",{}).pop(key,None)
        if page=="Translation":
            st.session_state["translation_frame"]=1
        elif page=="Transcription":
            st.session_state["strand_choice"]="Coding strand"
        st.session_state.pop("pending_example", None)
    pending = st.session_state.get("pending_workspace")
    if pending and pending[0] == page:
        _,values,provenance = st.session_state.pop("pending_workspace")
        st.session_state.update(values)
        st.session_state.setdefault("analysis_provenance",{}).update(provenance)
    PAGES.get(page, error_404)()
    add_social_sharing_buttons()
    footer()



TRANSLATIONS = {
    "Sequence Workspace": ["Espacio de secuencias", "Espace de séquences", "Sequenz-Arbeitsbereich", "અનુક્રમ કાર્યક્ષેત્ર", "अनुक्रम कार्यक्षेत्र", "序列工作区", "配列ワークスペース"],
    "Import nucleotide FASTA, fetch public NCBI records, and send sequences to any compatible analysis tool.": ["Importa FASTA de nucleótidos, recupera registros públicos de NCBI y envía secuencias a herramientas compatibles.", "Importez des FASTA nucléotidiques, récupérez des données publiques NCBI et envoyez les séquences aux outils compatibles.", "Nukleotid-FASTA importieren, öffentliche NCBI-Datensätze abrufen und Sequenzen mit kompatiblen Werkzeugen analysieren.", "ન્યુક્લિયોટાઇડ FASTA આયાત કરો, જાહેર NCBI રેકોર્ડ મેળવો અને સુસંગત સાધનમાં અનુક્રમ મોકલો.", "न्यूक्लियोटाइड FASTA आयात करें, सार्वजनिक NCBI रिकॉर्ड प्राप्त करें और संगत विश्लेषण टूल में अनुक्रम भेजें।", "导入核苷酸 FASTA、获取 NCBI 公共记录，并将序列发送至兼容的分析工具。", "ヌクレオチドFASTAを読み込み、NCBIの公開レコードを取得し、対応する分析ツールで解析できます。"],
    "Only use public or synthetic sequences. Uploaded data is kept in this session, not in the app database.": ["Usa solo secuencias públicas o sintéticas. Los datos se conservan en esta sesión, no en la base de datos.", "Utilisez uniquement des séquences publiques ou synthétiques. Les données importées restent dans cette session, pas dans la base de données.", "Nur öffentliche oder synthetische Sequenzen verwenden. Hochgeladene Daten bleiben in dieser Sitzung, nicht in der Datenbank.", "માત્ર જાહેર અથવા કૃત્રિમ અનુક્રમ વાપરો. અપલોડ કરેલો ડેટા આ સત્રમાં રહે છે, એપના ડેટાબેઝમાં નહીં.", "केवल सार्वजनिक या कृत्रिम अनुक्रम उपयोग करें। अपलोड डेटा इस सत्र में रहता है, ऐप डेटाबेस में नहीं।", "仅使用公开或合成序列。上传的数据仅保留在当前会话中，不存入应用数据库。", "公開配列または合成配列のみ使用してください。アップロードデータは現在のセッションに保持され、アプリのデータベースには保存されません。"],
    "Upload FASTA": ["Subir FASTA", "Importer FASTA", "FASTA hochladen", "FASTA અપલોડ", "FASTA अपलोड", "上传 FASTA", "FASTAをアップロード"],
    "Fetch from NCBI": ["Obtener de NCBI", "Récupérer depuis NCBI", "Von NCBI abrufen", "NCBI માંથી મેળવો", "NCBI से प्राप्त करें", "从 NCBI 获取", "NCBIから取得"],
    "Choose a nucleotide FASTA file": ["Elige un archivo FASTA de nucleótidos", "Choisissez un fichier FASTA nucléotidique", "Nukleotid-FASTA-Datei auswählen", "ન્યુક્લિયોટાઇડ FASTA ફાઇલ પસંદ કરો", "न्यूक्लियोटाइड FASTA फ़ाइल चुनें", "选择核苷酸 FASTA 文件", "ヌクレオチドFASTAファイルを選択"],
    "Limit: 2 MB, 100 records, 100,000 bases per record, 500,000 bases total.": ["Límite: 2 MB, 100 registros, 100 000 bases por registro y 500 000 en total.", "Limite : 2 Mo, 100 entrées, 100 000 bases par entrée et 500 000 au total.", "Grenze: 2 MB, 100 Datensätze, 100.000 Basen pro Datensatz, insgesamt 500.000.", "મર્યાદા: 2 MB, 100 રેકોર્ડ, પ્રતિ રેકોર્ડ 100,000 અને કુલ 500,000 બેઝ.", "सीमा: 2 MB, 100 रिकॉर्ड, प्रति रिकॉर्ड 100,000 और कुल 500,000 बेस।", "限制：2 MB、100 条记录、每条 100,000 个碱基、总计 500,000 个碱基。", "上限：2 MB、100レコード、1レコード100,000塩基、合計500,000塩基。"],
    "Import FASTA": ["Importar FASTA", "Importer FASTA", "FASTA importieren", "FASTA આયાત કરો", "FASTA आयात करें", "导入 FASTA", "FASTAを読み込む"],
    "Records imported.": ["Registros importados.", "Entrées importées.", "Datensätze importiert.", "રેકોર્ડ આયાત થયા.", "रिकॉर्ड आयात हो गए।", "已导入记录。", "レコードを読み込みました。"],
    "Download sample FASTA": ["Descargar FASTA de ejemplo", "Télécharger un FASTA d'exemple", "Beispiel-FASTA herunterladen", "નમૂના FASTA ડાઉનલોડ કરો", "नमूना FASTA डाउनलोड करें", "下载示例 FASTA", "サンプルFASTAをダウンロード"],
    "Load sample FASTA": ["Cargar FASTA de ejemplo", "Charger un FASTA d'exemple", "Beispiel-FASTA laden", "નમૂના FASTA લોડ કરો", "नमूना FASTA लोड करें", "加载示例 FASTA", "サンプルFASTAを読み込む"],
    "Enter an accession from the NCBI Nucleotide database. Fetching adds the record to your workspace.": ["Introduce un número de acceso de NCBI Nucleotide. El registro se añade al espacio de trabajo.", "Saisissez un identifiant d'accès de NCBI Nucleotide. L'entrée sera ajoutée à l'espace de travail.", "Eine Zugangsnummer aus NCBI Nucleotide eingeben. Der Datensatz wird dem Arbeitsbereich hinzugefügt.", "NCBI Nucleotide ની ઍક્સેશન સંખ્યા દાખલ કરો. રેકોર્ડ કાર્યક્ષેત્રમાં ઉમેરાશે.", "NCBI Nucleotide की एक्सेशन संख्या दर्ज करें। रिकॉर्ड कार्यक्षेत्र में जुड़ जाएगा।", "输入 NCBI Nucleotide 登录号。获取的记录将加入工作区。", "NCBI Nucleotideのアクセッション番号を入力してください。取得したレコードはワークスペースに追加されます。"],
    "NCBI accession": ["Acceso NCBI", "Accession NCBI", "NCBI-Zugangsnummer", "NCBI ઍક્સેશન", "NCBI एक्सेशन", "NCBI 登录号", "NCBIアクセッション番号"],
    "Limit to a nucleotide coordinate range": ["Limitar a un intervalo de nucleótidos", "Limiter à une plage de nucléotides", "Auf Nukleotidbereich begrenzen", "ન્યુક્લિયોટાઇડ સ્થાનની શ્રેણી સુધી મર્યાદિત કરો", "न्यूक्लियोटाइड निर्देशांक सीमा चुनें", "限制核苷酸坐标范围", "ヌクレオチド座標範囲を指定"],
    "Start (1-based)": ["Inicio (desde 1)", "Début (base 1)", "Start (ab 1)", "શરૂઆત (1 થી)", "आरंभ (1 से)", "起点（从 1 开始）", "開始（1基準）"],
    "End (inclusive)": ["Fin (incluido)", "Fin (incluse)", "Ende (einschließlich)", "અંત (સમાવિષ્ટ)", "अंत (समेत)", "终点（含）", "終了（含む）"],
    "Live NCBI retrieval requires the app owner to configure NCBI_EMAIL in Streamlit secrets. No API key is needed.": ["Para acceder a NCBI, el propietario debe configurar NCBI_EMAIL en Streamlit Secrets. No se necesita clave API.", "L'accès NCBI nécessite NCBI_EMAIL dans les secrets Streamlit du propriétaire. Aucune clé API requise.", "Für den NCBI-Abruf muss der Betreiber NCBI_EMAIL in Streamlit Secrets konfigurieren. Kein API-Schlüssel nötig.", "NCBI મેળવવા માટે એપ માલિકે Streamlit secrets માં NCBI_EMAIL સેટ કરવું જરૂરી છે. API કી જરૂરી નથી.", "NCBI प्राप्ति के लिए ऐप स्वामी को Streamlit secrets में NCBI_EMAIL सेट करना होगा। API कुंजी ज़रूरी नहीं।", "实时获取 NCBI 记录需应用所有者在 Streamlit secrets 中设置 NCBI_EMAIL。无需 API 密钥。", "NCBIのリアルタイム取得には、管理者がStreamlit secretsにNCBI_EMAILを設定する必要があります。APIキーは不要です。"],
    "Fetch sequence": ["Obtener secuencia", "Récupérer la séquence", "Sequenz abrufen", "અનુક્રમ મેળવો", "अनुक्रम प्राप्त करें", "获取序列", "配列を取得"],
    "Retrieving sequence from NCBI…": ["Recuperando secuencia de NCBI…", "Récupération depuis NCBI…", "Sequenz wird von NCBI abgerufen…", "NCBI માંથી અનુક્રમ મેળવી રહ્યા છીએ…", "NCBI से अनुक्रम प्राप्त हो रहा है…", "正在从 NCBI 获取序列…", "NCBIから配列を取得しています…"],
    "View record on NCBI": ["Ver registro en NCBI", "Voir l'entrée sur NCBI", "Datensatz auf NCBI anzeigen", "NCBI પર રેકોર્ડ જુઓ", "NCBI पर रिकॉर्ड देखें", "在 NCBI 查看记录", "NCBIでレコードを表示"],
    "NCBI Nucleotide": ["NCBI Nucleotide", "NCBI Nucleotide", "NCBI Nucleotide", "NCBI Nucleotide", "NCBI Nucleotide", "NCBI Nucleotide", "NCBI Nucleotide"],
    "NCBI E-utilities documentation": ["Documentación de NCBI E-utilities", "Documentation NCBI E-utilities", "NCBI E-utilities-Dokumentation", "NCBI E-utilities દસ્તાવેજીકરણ", "NCBI E-utilities दस्तावेज़", "NCBI E-utilities 文档", "NCBI E-utilitiesドキュメント"],
    "Import a FASTA file, load the sample, or retrieve a public NCBI record to get started.": ["Importa un FASTA, carga el ejemplo u obtén un registro público de NCBI.", "Importez un FASTA, chargez l'exemple ou récupérez une entrée publique NCBI.", "FASTA importieren, Beispiel laden oder öffentlichen NCBI-Datensatz abrufen.", "શરૂ કરવા FASTA આયાત કરો, નમૂનો લોડ કરો અથવા જાહેર NCBI રેકોર્ડ મેળવો.", "शुरू करने के लिए FASTA आयात करें, नमूना लोड करें या सार्वजनिक NCBI रिकॉर्ड प्राप्त करें।", "导入 FASTA、加载示例或获取 NCBI 公共记录以开始。", "FASTAを読み込むか、サンプルまたはNCBIの公開レコードを取得してください。"],
    "Clear workspace": ["Vaciar espacio de trabajo", "Vider l'espace de travail", "Arbeitsbereich leeren", "કાર્યક્ષેત્ર સાફ કરો", "कार्यक्षेत्र साफ़ करें", "清空工作区", "ワークスペースをクリア"],
    "Imported records": ["Registros importados", "Entrées importées", "Importierte Datensätze", "આયાત કરેલા રેકોર્ડ", "आयातित रिकॉर्ड", "已导入记录", "読み込んだレコード"],
    "GC percentage excludes ambiguous bases from the denominator; a missing value means no known bases.": ["El porcentaje GC excluye las bases ambiguas del denominador; un valor ausente indica que no hay bases conocidas.", "Le pourcentage GC exclut les bases ambiguës du dénominateur ; une valeur manquante indique l'absence de bases connues.", "Der GC-Anteil schließt mehrdeutige Basen aus dem Nenner aus; ein fehlender Wert bedeutet keine bekannten Basen.", "GC ટકા માટે છેદમાં અસ્પષ્ટ બેઝ ગણાતા નથી; ખાલી મૂલ્યનો અર્થ જાણીતા બેઝ નથી.", "GC प्रतिशत के हर में अस्पष्ट बेस नहीं होते; रिक्त मान का अर्थ कोई ज्ञात बेस नहीं है।", "GC 百分比的分母不含模糊碱基；缺失值表示没有已知碱基。", "GC割合の分母には曖昧塩基を含めません。欠損値は既知の塩基がないことを示します。"],
    "Download summary CSV": ["Descargar resumen CSV", "Télécharger le résumé CSV", "Zusammenfassung als CSV laden", "સારાંશ CSV ડાઉનલોડ કરો", "सारांश CSV डाउनलोड करें", "下载摘要 CSV", "概要CSVをダウンロード"],
    "Download all records as FASTA": ["Descargar todos los registros como FASTA", "Télécharger toutes les entrées en FASTA", "Alle Datensätze als FASTA laden", "બધા રેકોર્ડ FASTA માં ડાઉનલોડ કરો", "सभी रिकॉर्ड FASTA में डाउनलोड करें", "下载所有记录为 FASTA", "全レコードをFASTAでダウンロード"],
    "Choose a record": ["Elige un registro", "Choisissez une entrée", "Datensatz auswählen", "રેકોર્ડ પસંદ કરો", "रिकॉर्ड चुनें", "选择记录", "レコードを選択"],
    "Choose a second record": ["Elige un segundo registro", "Choisissez une deuxième entrée", "Zweiten Datensatz auswählen", "બીજો રેકોર્ડ પસંદ કરો", "दूसरा रिकॉर्ड चुनें", "选择第二条记录", "2番目のレコードを選択"],
    "View original source": ["Ver fuente original", "Voir la source originale", "Originalquelle ansehen", "મૂળ સ્રોત જુઓ", "मूल स्रोत देखें", "查看原始来源", "元の情報源を表示"],
    "Preview: first 300 bases.": ["Vista previa: primeras 300 bases.", "Aperçu : 300 premières bases.", "Vorschau: erste 300 Basen.", "પૂર્વદર્શન: પ્રથમ 300 બેઝ.", "पूर्वावलोकन: पहले 300 बेस।", "预览：前 300 个碱基。", "プレビュー：最初の300塩基。"],
    "Analyze selected records": ["Analizar registros seleccionados", "Analyser les entrées sélectionnées", "Ausgewählte Datensätze analysieren", "પસંદ કરેલા રેકોર્ડનું વિશ્લેષણ કરો", "चयनित रिकॉर्ड का विश्लेषण करें", "分析所选记录", "選択レコードを分析"],
    "Open analysis": ["Abrir análisis", "Ouvrir l'analyse", "Analyse öffnen", "વિશ્લેષણ ખોલો", "विश्लेषण खोलें", "打开分析", "分析を開く"],
    "Download analysis report": ["Descargar informe de análisis", "Télécharger le rapport d'analyse", "Analysebericht herunterladen", "વિશ્લેષણ અહેવાલ ડાઉનલોડ કરો", "विश्लेषण रिपोर्ट डाउनलोड करें", "下载分析报告", "分析レポートをダウンロード"],
    "Analysis report": ["Informe de análisis", "Rapport d'analyse", "Analysebericht", "વિશ્લેષણ અહેવાલ", "विश्लेषण रिपोर्ट", "分析报告", "分析レポート"],
    "Parameters": ["Parámetros", "Paramètres", "Parameter", "પરિમાણો", "पैरामीटर", "参数", "パラメータ"],
    "Results": ["Resultados", "Résultats", "Ergebnisse", "પરિણામો", "परिणाम", "结果", "結果"],
    "Input sequences": ["Secuencias de entrada", "Séquences d'entrée", "Eingabesequenzen", "ઇનપુટ અનુક્રમો", "इनपुट अनुक्रम", "输入序列", "入力配列"],
    "Sequence": ["Secuencia", "Séquence", "Sequenz", "અનુક્રમ", "अनुक्रम", "序列", "配列"],
    "Source": ["Fuente", "Source", "Quelle", "સ્રોત", "स्रोत", "来源", "情報源"],
    "Method": ["Método", "Méthode", "Methode", "પદ્ધતિ", "विधि", "方法", "方法"],
    "Manual input": ["Entrada manual", "Saisie manuelle", "Manuelle Eingabe", "મેન્યુઅલ ઇનપુટ", "मैनुअल इनपुट", "手动输入", "手動入力"],
    "Uploaded FASTA": ["FASTA cargado", "FASTA importé", "Hochgeladene FASTA", "અપલોડ કરેલ FASTA", "अपलोड किया गया FASTA", "上传的 FASTA", "アップロードFASTA"],
    "Synthetic sample": ["Ejemplo sintético", "Exemple synthétique", "Synthetisches Beispiel", "કૃત્રિમ નમૂનો", "कृत्रिम नमूना", "合成示例", "合成サンプル"],
    "NCBI": ["NCBI", "NCBI", "NCBI", "NCBI", "NCBI", "NCBI", "NCBI"],
    "Record": ["Registro", "Entrée", "Datensatz", "રેકોર્ડ", "रिकॉर्ड", "记录", "レコード"],
    "Base": ["Base", "Base", "Base", "બેઝ", "बेस", "碱基", "塩基"],
    "Ambiguous bases": ["Bases ambiguas", "Bases ambiguës", "Mehrdeutige Basen", "અસ્પષ્ટ બેઝ", "अस्पष्ट बेस", "模糊碱基", "曖昧塩基"],
    "GC (%) among known bases": ["GC (%) de bases conocidas", "GC (%) des bases connues", "GC (%) bekannter Basen", "જાણીતા બેઝમાં GC (%)", "ज्ञात बेस में GC (%)", "已知碱基中 GC (%)", "既知塩基中のGC (%)"],
    "Choose a nonempty FASTA file of at most 2 MB.": ["Elige un FASTA no vacío de hasta 2 MB.", "Choisissez un FASTA non vide de 2 Mo maximum.", "Nichtleere FASTA-Datei mit höchstens 2 MB wählen.", "વધુમાં વધુ 2 MB ની ખાલી ન હોય તેવી FASTA પસંદ કરો.", "अधिकतम 2 MB की गैर-खाली FASTA फ़ाइल चुनें।", "请选择非空且不超过 2 MB 的 FASTA 文件。", "空でない2 MB以下のFASTAファイルを選択してください。"],
    "FASTA must be UTF-8 text.": ["El FASTA debe ser texto UTF-8.", "Le FASTA doit être au format texte UTF-8.", "FASTA muss UTF-8-Text sein.", "FASTA UTF-8 લખાણ હોવું જોઈએ.", "FASTA UTF-8 पाठ होना चाहिए।", "FASTA 必须为 UTF-8 文本。", "FASTAはUTF-8テキストである必要があります。"],
    "Every FASTA header must have a sequence.": ["Cada cabecera FASTA debe tener una secuencia.", "Chaque en-tête FASTA doit avoir une séquence.", "Jeder FASTA-Header muss eine Sequenz enthalten.", "દરેક FASTA હેડરનો અનુક્રમ હોવો જરૂરી છે.", "प्रत्येक FASTA शीर्षक में अनुक्रम होना चाहिए।", "每个 FASTA 标题必须包含序列。", "すべてのFASTAヘッダーに配列が必要です。"],
    "A nucleotide record cannot mix T and U.": ["Un registro no puede mezclar T y U.", "Une entrée ne peut pas mélanger T et U.", "Ein Datensatz darf T und U nicht mischen.", "એક રેકોર્ડમાં T અને U મિશ્રિત ન હોવા જોઈએ.", "एक रिकॉर्ड में T और U मिश्रित नहीं हो सकते।", "同一核苷酸记录不能混用 T 和 U。", "1つのレコードにTとUを混在させることはできません。"],
    "Limit: 100 records and 500,000 total bases.": ["Límite: 100 registros y 500 000 bases totales.", "Limite : 100 entrées et 500 000 bases au total.", "Grenze: 100 Datensätze und insgesamt 500.000 Basen.", "મર્યાદા: 100 રેકોર્ડ અને કુલ 500,000 બેઝ.", "सीमा: 100 रिकॉर्ड और कुल 500,000 बेस।", "限制：100 条记录和总计 500,000 个碱基。", "上限：100レコード、合計500,000塩基。"],
    "FASTA headers must contain 1–512 printable characters.": ["Las cabeceras FASTA deben tener de 1 a 512 caracteres imprimibles.", "Les en-têtes FASTA doivent contenir de 1 à 512 caractères imprimables.", "FASTA-Header müssen 1–512 druckbare Zeichen enthalten.", "FASTA હેડરમાં 1–512 છાપી શકાય તેવા અક્ષરો હોવા જોઈએ.", "FASTA शीर्षक में 1–512 प्रिंट योग्य अक्षर होने चाहिए।", "FASTA 标题必须包含 1–512 个可打印字符。", "FASTAヘッダーは1～512文字の表示可能な文字である必要があります。"],
    "FASTA records must begin with a > header.": ["Los registros FASTA deben empezar con una cabecera >.", "Les entrées FASTA doivent commencer par un en-tête >.", "FASTA-Datensätze müssen mit einem >-Header beginnen.", "FASTA રેકોર્ડ > હેડરથી શરૂ થવા જોઈએ.", "FASTA रिकॉर्ड > शीर्षक से शुरू होने चाहिए।", "FASTA 记录必须以 > 标题开头。", "FASTAレコードは > ヘッダーから始めてください。"],
    "Use nucleotide FASTA (IUPAC bases only; no gaps or protein sequences).": ["Usa FASTA de nucleótidos (solo bases IUPAC; sin huecos ni secuencias proteicas).", "Utilisez un FASTA nucléotidique (bases IUPAC uniquement, sans lacunes ni protéines).", "Nukleotid-FASTA verwenden (nur IUPAC-Basen; keine Lücken oder Proteinsequenzen).", "ન્યુક્લિયોટાઇડ FASTA વાપરો (માત્ર IUPAC બેઝ; ગેપ અથવા પ્રોટીન અનુક્રમ નહીં).", "न्यूक्लियोटाइड FASTA उपयोग करें (केवल IUPAC बेस; गैप या प्रोटीन अनुक्रम नहीं)।", "使用核苷酸 FASTA（仅 IUPAC 碱基；不含缺口或蛋白质序列）。", "ヌクレオチドFASTAを使用してください（IUPAC塩基のみ、ギャップやタンパク質配列は不可）。"],
    "Limit: 100,000 bases per record. Select a smaller region.": ["Límite: 100 000 bases por registro. Elige una región menor.", "Limite : 100 000 bases par entrée. Choisissez une région plus petite.", "Grenze: 100.000 Basen pro Datensatz. Einen kleineren Bereich wählen.", "મર્યાદા: પ્રતિ રેકોર્ડ 100,000 બેઝ. નાનો વિસ્તાર પસંદ કરો.", "सीमा: प्रति रिकॉर्ड 100,000 बेस। छोटा क्षेत्र चुनें।", "限制：每条记录 100,000 个碱基。请选择较小区域。", "1レコード100,000塩基までです。より小さい範囲を選択してください。"],
    "No FASTA records found.": ["No se encontraron registros FASTA.", "Aucune entrée FASTA trouvée.", "Keine FASTA-Datensätze gefunden.", "કોઈ FASTA રેકોર્ડ મળ્યો નથી.", "कोई FASTA रिकॉर्ड नहीं मिला।", "未找到 FASTA 记录。", "FASTAレコードが見つかりません。"],
    "Enter one NCBI nucleotide accession, e.g. NM_000518.5.": ["Introduce un acceso nucleotídico NCBI, p. ej. NM_000518.5.", "Saisissez une accession nucléotidique NCBI, p. ex. NM_000518.5.", "Eine NCBI-Nukleotid-Zugangsnummer eingeben, z. B. NM_000518.5.", "એક NCBI ન્યુક્લિયોટાઇડ ઍક્સેશન દાખલ કરો, જેમ કે NM_000518.5.", "एक NCBI न्यूक्लियोटाइड एक्सेशन दर्ज करें, जैसे NM_000518.5।", "输入一个 NCBI 核苷酸登录号，例如 NM_000518.5。", "NCBIヌクレオチドアクセッション番号を1つ入力してください（例：NM_000518.5）。"],
    "NCBI retrieval needs a valid developer contact email in app settings.": ["El acceso NCBI requiere un correo de contacto válido del desarrollador en la configuración.", "L'accès NCBI nécessite une adresse e-mail développeur valide dans les paramètres.", "NCBI-Abruf erfordert eine gültige Entwickler-E-Mail in den App-Einstellungen.", "NCBI મેળવવા માટે એપ સેટિંગ્સમાં માન્ય ડેવલપર ઈમેલ જરૂરી છે.", "NCBI प्राप्ति के लिए ऐप सेटिंग्स में मान्य डेवलपर ईमेल ज़रूरी है।", "获取 NCBI 数据需要在应用设置中配置有效的开发者联系邮箱。", "NCBI取得にはアプリ設定に有効な開発者連絡先メールアドレスが必要です。"],
    "Choose a valid 1-based region of at most 100,000 bases.": ["Elige un intervalo válido desde 1, de hasta 100 000 bases.", "Choisissez une plage valide à partir de 1, de 100 000 bases maximum.", "Gültigen Bereich ab 1 mit höchstens 100.000 Basen wählen.", "1 થી શરૂ થતો વધુમાં વધુ 100,000 બેઝનો માન્ય વિસ્તાર પસંદ કરો.", "1 से शुरू होने वाला अधिकतम 100,000 बेस का मान्य क्षेत्र चुनें।", "选择有效的从 1 开始且最多 100,000 个碱基的区域。", "1基準で100,000塩基以下の有効な範囲を指定してください。"],
    "NCBI is rate limiting requests. Try again later.": ["NCBI está limitando las peticiones. Inténtalo más tarde.", "NCBI limite le débit des requêtes. Réessayez plus tard.", "NCBI begrenzt Anfragen. Später erneut versuchen.", "NCBI વિનંતીઓ મર્યાદિત કરી રહ્યું છે. પછી ફરી પ્રયાસ કરો.", "NCBI अनुरोध सीमित कर रहा है। बाद में फिर प्रयास करें।", "NCBI 正在限制请求频率，请稍后重试。", "NCBIがリクエストを制限しています。後でもう一度試してください。"],
    "NCBI could not find this accession or region.": ["NCBI no encontró este acceso o intervalo.", "NCBI n'a pas trouvé cette accession ou région.", "NCBI konnte die Zugangsnummer oder Region nicht finden.", "NCBI આ ઍક્સેશન અથવા વિસ્તાર શોધી શક્યું નથી.", "NCBI को यह एक्सेशन या क्षेत्र नहीं मिला।", "NCBI 未找到该登录号或区域。", "NCBIでこのアクセッション番号または範囲が見つかりません。"],
    "NCBI is temporarily unavailable. Try again later.": ["NCBI no está disponible temporalmente. Inténtalo más tarde.", "NCBI est temporairement indisponible. Réessayez plus tard.", "NCBI ist vorübergehend nicht verfügbar. Später erneut versuchen.", "NCBI અસ્થાયી રીતે ઉપલબ્ધ નથી. પછી પ્રયાસ કરો.", "NCBI अस्थायी रूप से अनुपलब्ध है। बाद में पुनः प्रयास करें।", "NCBI 暂时不可用，请稍后重试。", "NCBIは一時的に利用できません。後でもう一度試してください。"],
    "NCBI could not be reached. Check your connection or try again later.": ["No se pudo conectar con NCBI. Comprueba la conexión o inténtalo más tarde.", "Impossible de joindre NCBI. Vérifiez la connexion ou réessayez plus tard.", "NCBI nicht erreichbar. Verbindung prüfen oder später versuchen.", "NCBI સુધી પહોંચી શકાયું નથી. કનેક્શન તપાસો અથવા પછી પ્રયાસ કરો.", "NCBI तक पहुँच नहीं सकी। कनेक्शन जाँचें या बाद में प्रयास करें।", "无法连接 NCBI，请检查连接或稍后重试。", "NCBIに接続できません。接続を確認するか、後でもう一度試してください。"],
    "NCBI did not return a valid FASTA record. Check the accession and region.": ["NCBI no devolvió un FASTA válido. Comprueba el acceso y el intervalo.", "NCBI n'a pas renvoyé de FASTA valide. Vérifiez l'accession et la région.", "NCBI lieferte kein gültiges FASTA. Zugangsnummer und Bereich prüfen.", "NCBI એ માન્ય FASTA રેકોર્ડ આપ્યો નથી. ઍક્સેશન અને વિસ્તાર તપાસો.", "NCBI ने मान्य FASTA रिकॉर्ड नहीं लौटाया। एक्सेशन और क्षेत्र जाँचें।", "NCBI 未返回有效 FASTA 记录；请检查登录号和区域。", "NCBIが有効なFASTAレコードを返しませんでした。番号と範囲を確認してください。"],
    "NCBI did not return a single nucleotide record.": ["NCBI no devolvió un único registro nucleotídico.", "NCBI n'a pas renvoyé une seule entrée nucléotidique.", "NCBI lieferte keinen einzelnen Nukleotid-Datensatz.", "NCBI એ એક ન્યુક્લિયોટાઇડ રેકોર્ડ આપ્યો નથી.", "NCBI ने एकल न्यूक्लियोटाइड रिकॉर्ड नहीं लौटाया।", "NCBI 未返回单条核苷酸记录。", "NCBIが単一のヌクレオチドレコードを返しませんでした。"],
    "NCBI did not return the full requested region. Check the coordinates.": ["NCBI no devolvió toda la región solicitada. Comprueba las coordenadas.", "NCBI n'a pas renvoyé toute la région demandée. Vérifiez les coordonnées.", "NCBI lieferte nicht den gesamten angeforderten Bereich. Koordinaten prüfen.", "NCBI એ સંપૂર્ણ માંગેલો વિસ્તાર આપ્યો નથી. સ્થાન તપાસો.", "NCBI ने पूरा अनुरोधित क्षेत्र नहीं लौटाया। निर्देशांक जाँचें।", "NCBI 未返回完整请求区域，请检查坐标。", "NCBIが指定範囲全体を返しませんでした。座標を確認してください。"],
    "Choose two records for this tool.": ["Elige dos registros para esta herramienta.", "Choisissez deux entrées pour cet outil.", "Zwei Datensätze für dieses Werkzeug auswählen.", "આ સાધન માટે બે રેકોર્ડ પસંદ કરો.", "इस टूल के लिए दो रिकॉर्ड चुनें।", "为此工具选择两条记录。", "このツールには2つのレコードを選択してください。"],
    "This tool requires unambiguous DNA; Translation also accepts unambiguous RNA.": ["Esta herramienta requiere ADN sin ambigüedades; Traducción también acepta ARN sin ambigüedades.", "Cet outil requiert de l'ADN non ambigu ; Traduction accepte aussi l'ARN non ambigu.", "Dieses Werkzeug benötigt eindeutige DNA; Translation akzeptiert auch eindeutige RNA.", "આ સાધનને સ્પષ્ટ DNA જરૂરી છે; Translation સ્પષ્ટ RNA પણ સ્વીકારે છે.", "इस टूल को स्पष्ट DNA चाहिए; Translation स्पष्ट RNA भी स्वीकार करता है।", "此工具需要无模糊碱基的 DNA；翻译也接受无模糊碱基的 RNA。", "このツールには曖昧塩基のないDNAが必要です。翻訳では曖昧塩基のないRNAも使えます。"],
    "Alignment tools accept at most 2,000 bases per sequence.": ["La alineación acepta hasta 2 000 bases por secuencia.", "Les outils d'alignement acceptent au maximum 2 000 bases par séquence.", "Alignments erlauben höchstens 2.000 Basen pro Sequenz.", "ગોઠવણી સાધનો પ્રતિ અનુಕ್ರಮ વધુમાં વધુ 2,000 બેઝ સ્વીકારે છે.", "संरेखण टूल प्रति अनुक्रम अधिकतम 2,000 बेस स्वीकार करते हैं।", "比对工具每条序列最多接受 2,000 个碱基。", "アラインメントツールは1配列2,000塩基までです。"],
    "About Us": ["Sobre nosotros", "À propos", "Über uns", "અમારા વિશે", "हमारे बारे में", "关于我们", "私たちについて"],
    "Accessibility Settings": ["Accesibilidad", "Accessibilité", "Barrierefreiheit", "સુગમતા", "सुलभता", "无障碍设置", "アクセシビリティ"],
    "Account (optional)": ["Cuenta (opcional)", "Compte (facultatif)", "Konto (optional)", "ખાતું (વૈકલ્પિક)", "खाता (वैकल्पिक)", "账户（可选）", "アカウント（任意）"],
    "Account created! Sign in using the sidebar.": ["Cuenta creada. Inicia sesión en la barra lateral.", "Compte créé. Connectez-vous dans la barre latérale.", "Konto erstellt. In der Seitenleiste anmelden.", "ખાતું બન્યું. સાઇડબારમાં પ્રવેશ કરો.", "खाता बन गया। साइडबार से लॉग इन करें।", "账户已创建，请从侧边栏登录。", "登録完了。サイドバーからログインしてください。"],
    "Accounts, feedback and subscriptions are stored locally; no external email or analytics is connected.": ["Cuentas, comentarios y suscripciones locales; sin correo ni analítica externos.", "Comptes, commentaires et abonnements locaux ; ni mail ni analyse externe.", "Konten, Feedback und Abos lokal; keine externen Mail- oder Analysedienste.", "ખાતાં, પ્રતિસાદ, સબ્સ્ક્રિપ્શન સ્થાનિક; બાહ્ય ઇમેઇલ કે એનાલિટિક્સ નહીં.", "खाते, प्रतिक्रिया और सदस्यताएँ स्थानीय; बाहरी ईमेल या एनालिटिक्स नहीं।", "账户、反馈、订阅本地保存；未连接外部邮件或分析。", "アカウント、フィードバック、購読はローカル保存。外部メール・分析未接続。"],
    "Alignment score": ["Puntuación de alineación", "Score d’alignement", "Alignment-Punktzahl", "ગોઠવણી સ્કોર", "संरेखण स्कोर", "比对得分", "アラインメントスコア"],
    "Alignments": ["Alineaciones", "Alignements", "Alignments", "ગોઠવણીઓ", "संरेखण", "序列比对", "アラインメント"],
    "All datasets here are synthetic, reproducible educational demonstrations, not experimental measurements.": ["Datos sintéticos reproducibles para aprender, no mediciones experimentales.", "Données synthétiques reproductibles, pas des mesures expérimentales.", "Reproduzierbare synthetische Lerndaten, keine Messungen.", "આ શૈક્ષણિક કૃત્રિમ ડેટા છે, પ્રયોગના માપ નહીં.", "ये पुनरुत्पाद्य कृत्रिम शैक्षिक डेटा हैं, प्रायोगिक माप नहीं।", "这些是可复现的合成教学数据，不是实验测量。", "再現可能な合成教育データであり、実験測定ではありません。"],
    "All educational tools are free to use without an account.": ["Todas las herramientas educativas son gratuitas y no requieren cuenta.", "Tous les outils éducatifs sont gratuits, sans compte.", "Alle Lernwerkzeuge sind kostenlos und ohne Konto nutzbar.", "બધા શૈક્ષણિક સાધનો ખાતા વિના મફત છે.", "सभी शैक्षिक उपकरण बिना खाते के निःशुल्क हैं।", "所有教学工具均免费，无需账户。", "すべての教育ツールは無料で、アカウント不要です。"],
    "An educational toolkit for DNA sequence analysis, alignment and interactive biology simulations.": ["Herramientas educativas de análisis de ADN, alineación y simulación biológica.", "Outils éducatifs pour analyser et aligner l’ADN et simuler la biologie.", "Lernwerkzeuge für DNA-Analyse, Alignment und biologische Simulationen.", "ડીએનએ વિશ્લેષણ, ગોઠવણી અને જીવવિજ્ઞાન સિમ્યુલેશન માટે શૈક્ષણિક સાધનો.", "डीएनए विश्लेषण, संरेखण और जीवविज्ञान सिमुलेशन के शैक्षिक उपकरण।", "DNA分析、比对和交互生物模拟教学工具。", "DNA解析、アラインメント、対話型生物シミュレーションの教育ツール。"],
    "Ask about a bioinformatics tool": ["Pregunta sobre una herramienta", "Posez une question sur un outil", "Frage zu einem Bioinformatik-Werkzeug", "બાયોઇન્ફોર્મેટિક્સ સાધન વિશે પૂછો", "जैवसूचना विज्ञान उपकरण के बारे में पूछें", "询问生物信息学工具", "バイオ情報ツールについて質問"],
    "Average-link hierarchical clustering of synthetic expression profiles using Euclidean distances. Cluster labels are illustrative, not biological annotations.": ["Agrupación jerárquica de datos sintéticos por distancia euclídea y enlace promedio; no anotaciones biológicas.", "Classification hiérarchique moyenne de données synthétiques, distance euclidienne ; pas d’annotations biologiques.", "Hierarchisches Average-Link-Clustering synthetischer Daten mit euklidischer Distanz; keine biologischen Annotationen.", "કૃત્રિમ અભિવ્યક્તિનું યુક્લિડિયન અંતરથી સરેરાશ-લિંક ક્લસ્ટરિંગ; જૈવિક ટિપ્પણી નહીં.", "कृत्रिम अभिव्यक्ति का यूक्लिडियन दूरी से औसत-लिंक पदानुक्रमित क्लस्टरिंग; जैविक एनोटेशन नहीं।", "合成表达数据的欧氏距离平均链接层次聚类；标签不代表生物注释。", "合成発現データをユークリッド距離・平均連結法で階層クラスタリング。生物学的注釈ではありません。"],
    "Back home": ["Volver al inicio", "Retour à l’accueil", "Zur Startseite", "હોમ પર પાછા", "होम पर वापस", "返回首页", "ホームに戻る"],
    "Base Composition of DNA Sequence": ["Composición de bases del ADN", "Composition en bases de l’ADN", "DNA-Basenzusammensetzung", "ડીએનએ બેઝ રચના", "डीएनए क्षार संरचना", "DNA碱基组成", "DNA塩基組成"],
    "Bioinformatics Chatbot": ["Chatbot de bioinformática", "Chatbot de bioinformatique", "Bioinformatik-Chatbot", "બાયોઇન્ફોર્મેટિક્સ ચેટબોટ", "जैवसूचना विज्ञान चैटबॉट", "生物信息学聊天助手", "バイオ情報チャットボット"],
    "Bioinformatics Tool": ["Herramienta de bioinformática", "Outil de bioinformatique", "Bioinformatik-Werkzeug", "બાયોઇન્ફોર્મેટિક્સ સાધન", "जैवसूचना विज्ञान उपकरण", "生物信息学工具", "バイオ情報ツール"],
    "Bioinformatics Tool — quick reference": ["Bioinformática — guía rápida", "Bioinformatique — aide-mémoire", "Bioinformatik — Kurzübersicht", "બાયોઇન્ફોર્મેટિક્સ — ઝડપી માર્ગદર્શિકા", "जैवसूचना विज्ञान — त्वरित संदर्भ", "生物信息学快速指南", "バイオ情報クイックガイド"],
    "Bioinformatics Tool • Educational project. Results are not clinical interpretations.": ["Proyecto educativo. Resultados no clínicos.", "Projet éducatif. Résultats non cliniques.", "Lernprojekt. Keine klinische Interpretation.", "શૈક્ષણિક પ્રોજેક્ટ. ક્લિનિકલ અર્થઘટન નહીં.", "शैक्षिक परियोजना। नैदानिक व्याख्या नहीं।", "教学项目，结果不作临床解释。", "教育プロジェクト。臨床解釈ではありません。"],
    "Bioinformatics illustration": ["Herramienta de bioinformática — Ilustración", "Outil de bioinformatique — Illustration", "Bioinformatik-Werkzeug — Abbildung", "બાયોઇન્ફોર્મેટિક્સ સાધન — ચિત્ર", "जैवसूचना विज्ञान उपकरण — चित्र", "生物信息学工具 — 示意图", "バイオ情報ツール — 図"],
    "Candidate open reading frames on the provided 5′→3′ strand only; not confirmed genes. Coordinates are 1-based and inclusive.": ["Marcos abiertos candidatos en la hebra 5′→3′, no genes confirmados. Coordenadas inclusivas desde 1.", "Cadres ouverts candidats sur le brin 5′→3′, pas de gènes confirmés. Coordonnées inclusives à partir de 1.", "Kandidaten-ORFs im 5′→3′-Strang, keine bestätigten Gene. Koordinaten inklusiv ab 1.", "માત્ર 5′→3′ સ્ટ્રાન્ડના સંભવિત ORF; પુષ્ટિ થયેલા જીન નહીં. સ્થાન 1થી સમાવેશક.", "केवल 5′→3′ स्ट्रैंड के संभावित ORF; पुष्टि किए जीन नहीं। निर्देशांक 1 से समावेशी।", "仅给定5′→3′链的候选开放阅读框，并非已确认基因。坐标从1开始且含端点。", "入力5′→3′鎖の候補ORFであり、確定遺伝子ではありません。座標は1始まり・両端含む。"],
    "Certifications & Partnerships": ["Certificaciones y alianzas", "Certifications et partenariats", "Zertifizierungen und Partnerschaften", "પ્રમાણપત્રો અને ભાગીદારી", "प्रमाणपत्र और साझेदारियाँ", "认证与合作", "認証と提携"],
    "Certifications Page": ["Certificaciones y alianzas", "Certifications et partenariats", "Zertifizierungen und Partnerschaften", "પ્રમાણપત્રો અને ભાગીદારી", "प्रमाणपत्र और साझेदारियाँ", "认证与合作", "認証と提携"],
    "Chatbot": ["Chatbot", "Chatbot", "Chatbot", "ચેટબોટ", "चैटबॉट", "聊天助手", "チャットボット"],
    "Choose a Username": ["Elige un usuario", "Choisir un identifiant", "Benutzernamen wählen", "વપરાશકર્તા નામ પસંદ કરો", "उपयोगकर्ता नाम चुनें", "选择用户名", "ユーザー名を選択"],
    "Choose a language for the entire interface.": ["Elige el idioma de toda la interfaz.", "Choisissez la langue de toute l’interface.", "Sprache der gesamten Oberfläche wählen.", "સમગ્ર ઇન્ટરફેસની ભાષા પસંદ કરો.", "पूरे इंटरफ़ेस की भाषा चुनें।", "选择整个界面的语言。", "画面全体の言語を選択。"],
    "Choose a password between 8 and 128 characters.": ["Contraseña de 8 a 128 caracteres.", "Mot de passe de 8 à 128 caractères.", "Passwort mit 8–128 Zeichen.", "8 થી 128 અક્ષરનો પાસવર્ડ.", "8 से 128 वर्ण का पासवर्ड।", "密码需8–128字符。", "パスワードは8～128文字。"],
    "Choose a tool": ["Elige una herramienta", "Choisir un outil", "Werkzeug wählen", "સાધન પસંદ કરો", "उपकरण चुनें", "选择工具", "ツールを選択"],
    "Choose a topic": ["Elige un tema", "Choisir un sujet", "Thema wählen", "વિષય પસંદ કરો", "विषय चुनें", "选择主题", "トピックを選択"],
    "Choose a topic above for an explanation.": ["Elige un tema arriba para ver la explicación.", "Choisissez un sujet ci-dessus.", "Wähle oben ein Thema für eine Erklärung.", "સમજૂતી માટે ઉપર વિષય પસંદ કરો.", "व्याख्या के लिए ऊपर विषय चुनें।", "在上方选择主题以查看解释。", "上のトピックを選ぶと説明が表示されます。"],
    "Choose a username of 3–40 letters, numbers, dots, underscores or hyphens.": ["Usuario de 3–40 letras, números, puntos, guiones o guiones bajos.", "Identifiant de 3–40 lettres, chiffres, points, tirets ou underscores.", "3–40 Buchstaben, Zahlen, Punkte, Unterstriche oder Bindestriche.", "3–40 અક્ષર, અંક, બિંદુ, અંડરસ્કોર કે હાઇફન.", "3–40 अक्षर, अंक, बिंदु, अंडरस्कोर या हाइफ़न।", "用户名3–40位字母、数字、点、下划线或连字符。", "英数字・点・アンダースコア・ハイフン3～40文字。"],
    "Choose an analysis and load a working sample. You can edit the sample on the tool page.": ["Elige un análisis, carga un ejemplo y edítalo en su página.", "Choisissez une analyse, chargez un exemple et modifiez-le.", "Analyse wählen, Beispiel laden und auf der Werkzeugseite bearbeiten.", "વિશ્લેષણ પસંદ કરી નમૂનો લોડ કરો; તેને સંપાદિત કરી શકો છો.", "विश्लेषण चुनकर नमूना लोड करें; टूल पेज पर संपादित करें।", "选择分析并加载样例，可在工具页编辑。", "解析を選んでサンプルを読み込み、ツールページで編集できます。"],
    "Choose coding or template strand.": ["Elige hebra codificante o molde.", "Choisissez brin codant ou matrice.", "Codierstrang oder Matrizenstrang wählen.", "કોડિંગ કે ટેમ્પલેટ સ્ટ્રાન્ડ પસંદ કરો.", "कोडिंग या टेम्पलेट स्ट्रैंड चुनें।", "选择编码链或模板链。", "コード鎖または鋳型鎖を選択。"],
    "Clear chat": ["Borrar chat", "Effacer le chat", "Chat löschen", "ચેટ સાફ કરો", "चैट साफ़ करें", "清空聊天", "チャットを消去"],
    "Cluster": ["Grupo", "Groupe", "Cluster", "ક્લસ્ટર", "क्लस्टर", "聚类", "クラスタ"],
    "Coding strand": ["Hebra codificante", "Brin codant", "Codierstrang", "કોડિંગ સ્ટ્રાન્ડ", "कोडिंग स्ट्रैंड", "编码链", "コード鎖"],
    "Compare DNA": ["Comparar ADN", "Comparer l’ADN", "DNA vergleichen", "ડીએનએ સરખાવો", "डीएनए की तुलना", "比较DNA", "DNAを比較"],
    "Compare sequences and perform local or global alignments.": ["Compara secuencias con alineación local o global.", "Comparez les séquences, alignements locaux ou globaux.", "Sequenzen lokal oder global vergleichen.", "સ્થાનિક કે વૈશ્વિક ગોઠવણીથી ક્રમ સરખાવો.", "स्थानीय या वैश्विक संरेखण से अनुक्रम तुलना करें।", "比较序列并进行局部或全局比对。", "配列を比較し、局所・全体アラインメントを実行。"],
    "Compare two entire sequences.": ["Compara dos secuencias completas.", "Comparez deux séquences entières.", "Zwei vollständige Sequenzen vergleichen.", "બે સંપૂર્ણ ક્રમ સરખાવો.", "दो पूरे अनुक्रमों की तुलना करें।", "比较两个完整序列。", "2つの全配列を比較。"],
    "Concentration": ["Concentración", "Concentration", "Konzentration", "સાંદ્રતા", "सांद्रता", "浓度", "濃度"],
    "Condition": ["Condición", "Condition", "Bedingung", "સ્થિતિ", "स्थिति", "条件", "条件"],
    "Confirm Password": ["Confirmar contraseña", "Confirmer le mot de passe", "Passwort bestätigen", "પાસવર્ડ પુષ્ટિ", "पासवर्ड की पुष्टि", "确认密码", "パスワード確認"],
    "Contact": ["Contacto", "Contact", "Kontakt", "સંપર્ક", "संपर्क", "联系", "連絡先"],
    "Contact Us": ["Contáctanos", "Nous contacter", "Kontakt", "અમારો સંપર્ક કરો", "हमसे संपर्क करें", "联系我们", "お問い合わせ"],
    "Convert coding or template DNA to RNA.": ["Convierte ADN codificante o molde en ARN.", "Convertissez l’ADN codant ou matrice en ARN.", "Codier- oder Matrizen-DNA in RNA umwandeln.", "કોડિંગ કે ટેમ્પલેટ ડીએનએને આરએનએમાં ફેરવો.", "कोडिंग या टेम्पलेट डीएनए को आरएनए में बदलें।", "将编码或模板DNA转为RNA。", "コード鎖または鋳型DNAをRNAに変換。"],
    "Convert codons into amino acid symbols.": ["Convierte codones en símbolos de aminoácidos.", "Convertissez les codons en symboles d’acides aminés.", "Codons in Aminosäuresymbole übersetzen.", "કોડોનને એમિનો એસિડ ચિહ્નોમાં ફેરવો.", "कोडॉन को अमीनो अम्ल चिह्नों में बदलें।", "将密码子转换为氨基酸符号。", "コドンをアミノ酸記号に変換。"],
    "Copy the link below and paste it into Instagram or Snapchat if direct sharing is unavailable.": ["Copia el enlace y pégalo en Instagram o Snapchat si no puedes compartir directamente.", "Copiez le lien dans Instagram ou Snapchat si le partage direct est indisponible.", "Link kopieren und in Instagram oder Snapchat einfügen, falls nötig.", "સીધું શેર ન થાય તો લિંક કૉપી કરીને Instagram કે Snapchatમાં પેસ્ટ કરો.", "सीधा शेयर न हो तो लिंक कॉपी कर Instagram या Snapchat में पेस्ट करें।", "若无法直接分享，复制链接粘贴到Instagram或Snapchat。", "直接共有できない場合はリンクをコピーしInstagramまたはSnapchatに貼り付け。"],
    "Count": ["Recuento", "Nombre", "Anzahl", "ગણતરી", "गिनती", "计数", "カウント"],
    "Count mismatched positions in equal-length sequences.": ["Cuenta diferencias en secuencias de igual longitud.", "Comptez les positions différentes de séquences de même longueur.", "Abweichende Positionen gleich langer Sequenzen zählen.", "સમાન લંબાઈના ક્રમોમાં તફાવત ગણો.", "समान लंबाई के अनुक्रमों में भिन्न स्थान गिनें।", "统计等长序列的不同位置。", "同じ長さの配列の不一致位置を数える。"],
    "Count nucleotides, evaluate GC content and find k-mers.": ["Cuenta nucleótidos, GC y k-mers.", "Comptez les nucléotides, le GC et les k-mers.", "Nukleotide, GC-Gehalt und k-mere analysieren.", "ન્યુક્લિયોટાઇડ, GC અને k-mer ગણો.", "न्यूक्लियोटाइड, GC और k-mer गिनें।", "统计核苷酸、GC含量和k-mer。", "ヌクレオチド、GC含量、k-merを解析。"],
    "Count overlapping windows of k bases.": ["Cuenta ventanas superpuestas de k bases.", "Comptez les fenêtres chevauchantes de k bases.", "Überlappende Fenster mit k Basen zählen.", "k બેઝના ઓવરલેપ થતા ભાગ ગણો.", "k क्षार की अतिव्यापी खिड़कियाँ गिनें।", "统计重叠的k碱基窗口。", "重複するk塩基窓を数える。"],
    "Count the four DNA bases.": ["Cuenta las cuatro bases del ADN.", "Comptez les quatre bases de l’ADN.", "Vier DNA-Basen zählen.", "ડીએનએના ચાર બેઝ ગણો.", "डीएनए के चार क्षार गिनें।", "统计四种DNA碱基。", "DNAの4塩基を数える。"],
    "Create an account": ["Crear cuenta", "Créer un compte", "Konto erstellen", "ખાતું બનાવો", "खाता बनाएँ", "创建账户", "アカウント作成"],
    "Creates a local demo account; no email verification is sent.": ["Cuenta de demostración local, sin correo de verificación.", "Compte de démonstration local, aucune vérification par mail.", "Lokales Demokonto ohne E-Mail-Bestätigung.", "સ્થાનિક ડેમો ખાતું; ઇમેઇલ ચકાસણી નહીં.", "स्थानीय डेमो खाता; ईमेल सत्यापन नहीं।", "创建本地演示账户，不发送验证邮件。", "ローカルデモアカウント。確認メールなし。"],
    "DNA Sequence Base Composition": ["Composición de bases de ADN", "Composition des bases d’ADN", "DNA-Basenzusammensetzung", "ડીએનએ બેઝ રચના", "डीएनए क्षार संरचना", "DNA碱基组成", "DNA塩基組成"],
    "DNA Tools": ["Herramientas de ADN", "Outils ADN", "DNA-Werkzeuge", "ડીએનએ સાધનો", "डीएनए उपकरण", "DNA工具", "DNAツール"],
    "Decay time constant (minutes)": ["Constante de decaimiento (min)", "Constante de décroissance (min)", "Abklingzeitkonstante (Minuten)", "ક્ષય સમય સ્થિરાંક (મિનિટ)", "क्षय समय स्थिरांक (मिनट)", "衰减时间常数（分钟）", "減衰時定数（分）"],
    "Demo passwords are salted and hashed; local storage uses parameterized queries.": ["Contraseñas con salt y hash; consultas parametrizadas.", "Mots de passe salés et hachés ; requêtes paramétrées.", "Passwörter gesalzen und gehasht; parametrisierte Abfragen.", "ડેમો પાસવર્ડ સોલ્ટ અને હેશ; પેરામીટરાઇઝ્ડ ક્વેરી.", "डेमो पासवर्ड सॉल्ट और हैश; पैरामीटरयुक्त क्वेरी।", "演示密码加盐哈希，本地存储使用参数化查询。", "デモパスワードはソルト付きハッシュ、パラメータ化クエリを使用。"],
    "Download bioinformatics guide": ["Descargar guía de bioinformática", "Télécharger le guide de bioinformatique", "Bioinformatik-Leitfaden herunterladen", "બાયોઇન્ફોર્મેટિક્સ માર્ગદર્શિકા ડાઉનલોડ", "जैवसूचना विज्ञान मार्गदर्शिका डाउनलोड", "下载生物信息学指南", "バイオ情報ガイドをダウンロード"],
    "Download guide": ["Descargar guía", "Télécharger le guide", "Leitfaden herunterladen", "માર્ગદર્શિકા ડાઉનલોડ", "मार्गदर्शिका डाउनलोड", "下载指南", "ガイドをダウンロード"],
    "Download k-mer counts": ["Descargar recuentos k-mer", "Télécharger les comptages k-mer", "K-mer-Zählungen herunterladen", "k-mer ગણતરી ડાઉનલોડ", "k-mer गिनती डाउनलोड", "下载k-mer计数", "k-merカウントをダウンロード"],
    "Download the bioinformatics quick-reference guide.": ["Descarga la guía rápida.", "Téléchargez l’aide-mémoire.", "Kurzübersicht herunterladen.", "ઝડપી માર્ગદર્શિકા ડાઉનલોડ કરો.", "त्वरित संदर्भ डाउनलोड करें।", "下载快速参考指南。", "クイックガイドをダウンロード。"],
    "Downloadable Content": ["Contenido descargable", "Contenu téléchargeable", "Downloads", "ડાઉનલોડ સામગ્રી", "डाउनलोड सामग्री", "下载内容", "ダウンロードコンテンツ"],
    "Email Address": ["Correo electrónico", "Adresse e-mail", "E-Mail-Adresse", "ઇમેઇલ સરનામું", "ईमेल पता", "电子邮箱", "メールアドレス"],
    "Enable Grayscale Mode": ["Activar escala de grises", "Activer les niveaux de gris", "Graustufen aktivieren", "ગ્રેસ્કેલ ચાલુ કરો", "ग्रेस्केल चालू करें", "启用灰度", "グレースケールを有効化"],
    "Enable High Contrast Mode": ["Activar alto contraste", "Activer le contraste élevé", "Hohen Kontrast aktivieren", "ઉચ્ચ કોન્ટ્રાસ્ટ ચાલુ કરો", "उच्च कंट्रास्ट चालू करें", "启用高对比度", "高コントラストを有効化"],
    "Enable Larger Text": ["Aumentar el texto", "Agrandir le texte", "Größeren Text aktivieren", "મોટું લખાણ ચાલુ કરો", "बड़ा पाठ चालू करें", "放大文字", "文字を拡大"],
    "Enter DNA Sequence": ["Introduce secuencia de ADN", "Entrez une séquence ADN", "DNA-Sequenz eingeben", "ડીએનએ ક્રમ દાખલ કરો", "डीएनए अनुक्रम दर्ज करें", "输入DNA序列", "DNA配列を入力"],
    "Enter a DNA or RNA sequence:": ["Introduce ADN o ARN:", "Entrez une séquence ADN ou ARN :", "DNA- oder RNA-Sequenz eingeben:", "ડીએનએ કે આરએનએ ક્રમ દાખલ કરો:", "डीएनए या आरएनए अनुक्रम दर्ज करें:", "输入DNA或RNA序列：", "DNAまたはRNA配列を入力："],
    "Enter a DNA sequence (5′→3′):": ["Introduce ADN (5′→3′):", "Entrez l’ADN (5′→3′) :", "DNA-Sequenz (5′→3′) eingeben:", "ડીએનએ ક્રમ (5′→3′) દાખલ કરો:", "डीएनए अनुक्रम (5′→3′) दर्ज करें:", "输入DNA序列（5′→3′）：", "DNA配列（5′→3′）を入力："],
    "Enter a DNA sequence:": ["Introduce una secuencia de ADN:", "Entrez une séquence ADN :", "DNA-Sequenz eingeben:", "ડીએનએ ક્રમ દાખલ કરો:", "डीएनए अनुक्रम दर्ज करें:", "输入DNA序列：", "DNA配列を入力："],
    "Enter a nonempty sequence.": ["Introduce una secuencia no vacía.", "Entrez une séquence non vide.", "Nichtleere Sequenz eingeben.", "ખાલી ન હોય એવો ક્રમ દાખલ કરો.", "गैर-खाली अनुक्रम दर्ज करें।", "请输入非空序列。", "空でない配列を入力してください。"],
    "Enter another DNA sequence:": ["Introduce otra secuencia de ADN:", "Entrez une autre séquence ADN :", "Weitere DNA-Sequenz eingeben:", "બીજો ડીએનએ ક્રમ દાખલ કરો:", "दूसरा डीएनए अनुक्रम दर्ज करें:", "输入另一个DNA序列：", "別のDNA配列を入力："],
    "Enter coding DNA or RNA in the 5′→3′ direction. * denotes a stop codon. Translation is a frame-wise codon display, not protein prediction.": ["ADN codificante o ARN 5′→3′; * es parada. Codones por marco, no predicción de proteínas.", "ADN codant ou ARN 5′→3′ ; * = arrêt. Affichage par cadre, pas de prédiction protéique.", "Codierende DNA/RNA 5′→3′; * = Stopp. Codonanzeige je Leserahmen, keine Proteinvorhersage.", "કોડિંગ DNA/RNA 5′→3′; * સ્ટોપ કોડોન. ફ્રેમના કોડોન, પ્રોટીન આગાહી નહીં.", "कोडिंग DNA/RNA 5′→3′; * स्टॉप कोडॉन। फ्रेम के कोडॉन, प्रोटीन भविष्यवाणी नहीं।", "输入5′→3′编码DNA或RNA；*表示终止密码子。按阅读框显示，非蛋白质预测。", "5′→3′コードDNA/RNAを入力。*は終止コドン。読み枠ごとの表示でタンパク質予測ではありません。"],
    "Enter feedback before submitting.": ["Escribe comentarios antes de enviar.", "Saisissez un commentaire avant l’envoi.", "Vor dem Absenden Feedback eingeben.", "મોકલતાં પહેલાં પ્રતિસાદ લખો.", "भेजने से पहले प्रतिक्रिया लिखें।", "提交前请输入反馈。", "送信前にフィードバックを入力。"],
    "Enter the value of k:": ["Introduce el valor de k:", "Entrez la valeur de k :", "Wert für k eingeben:", "k નું મૂલ્ય દાખલ કરો:", "k का मान दर्ज करें:", "输入k值：", "kの値を入力："],
    "Enter your email": ["Introduce tu correo", "Entrez votre e-mail", "E-Mail eingeben", "તમારો ઇમેઇલ દાખલ કરો", "अपना ईमेल दर्ज करें", "输入邮箱", "メールを入力"],
    "Enter your name and a valid email address.": ["Introduce tu nombre y correo válido.", "Entrez votre nom et un e-mail valide.", "Name und gültige E-Mail eingeben.", "નામ અને માન્ય ઇમેઇલ દાખલ કરો.", "नाम और मान्य ईमेल दर्ज करें।", "输入姓名和有效邮箱。", "名前と有効なメールを入力。"],
    "Estimate symmetric text-block similarity.": ["Estima similitud simétrica de bloques.", "Estimez la similarité symétrique des blocs.", "Symmetrische Blockähnlichkeit schätzen.", "સમમિત લખાણ બ્લોક સમાનતા ગણો.", "सममित पाठ-ब्लॉक समानता आँकें।", "估计对称文本块相似度。", "対称な文字ブロック類似度を推定。"],
    "Example applications: comparing DNA fragments, counting k-mers, and exploring nucleotide composition.": ["Ejemplos: comparar ADN, contar k-mers y explorar composición.", "Exemples : comparer l’ADN, compter les k-mers et étudier la composition.", "Beispiele: DNA vergleichen, k-mere und Basen analysieren.", "ઉદાહરણ: ડીએનએ સરખામણી, k-mer અને બેઝ રચના.", "उदाहरण: डीएनए तुलना, k-mer और क्षार संरचना।", "示例：比较DNA片段、统计k-mer和核苷酸组成。", "例：DNA断片の比較、k-mer計数、塩基組成解析。"],
    "Explain topic": ["Explicar tema", "Expliquer le sujet", "Thema erklären", "વિષય સમજાવો", "विषय समझाएँ", "解释主题", "トピックを説明"],
    "Explore biology": ["Explorar biología", "Explorer la biologie", "Biologie erkunden", "જીવવિજ્ઞાન શોધો", "जीवविज्ञान का अन्वेषण", "探索生物学", "生物学を探索"],
    "Explore the interactive examples": ["Explorar ejemplos interactivos", "Explorer les exemples interactifs", "Interaktive Beispiele erkunden", "ઇન્ટરેક્ટિવ ઉદાહરણો જુઓ", "इंटरैक्टिव उदाहरण देखें", "探索交互示例", "対話型の例を見る"],
    "Explore the tools below. Open an analysis with a sample input or read the quick-reference guide.": ["Explora las herramientas con ejemplos o consulta la guía rápida.", "Explorez les outils avec un exemple ou l’aide-mémoire.", "Werkzeuge mit Beispielen erkunden oder Kurzübersicht lesen.", "નીચે સાધન નમૂના સાથે ખોલો કે માર્ગદર્શિકા વાંચો.", "नीचे नमूने से उपकरण खोलें या संदर्भ पढ़ें।", "探索下方工具、加载示例或阅读快速指南。", "下のツールでサンプルを開くかガイドを読む。"],
    "Expression Across Conditions": ["Expresión por condición", "Expression selon la condition", "Expression nach Bedingung", "સ્થિતિ પ્રમાણે અભિવ્યક્તિ", "स्थिति अनुसार अभिव्यक्ति", "不同条件的表达", "条件ごとの発現"],
    "FAQs": ["Preguntas frecuentes", "FAQ", "Häufige Fragen", "વારંવાર પૂછાતા પ્રશ્નો", "अक्सर पूछे जाने वाले प्रश्न", "常见问题", "よくある質問"],
    "FAQs Page": ["Preguntas frecuentes", "FAQ", "Häufige Fragen", "વારંવાર પૂછાતા પ્રશ્નો", "अक्सर पूछे जाने वाले प्रश्न", "常见问题", "よくある質問"],
    "Facebook": ["Facebook", "Facebook", "Facebook", "Facebook", "Facebook", "Facebook", "Facebook"],
    "Feedback": ["Comentarios", "Commentaires", "Feedback", "પ્રતિસાદ", "प्रतिक्रिया", "反馈", "フィードバック"],
    "Feedback is stored locally; do not include sensitive information.": ["Comentarios guardados localmente; no incluyas datos sensibles.", "Commentaires stockés localement ; évitez les données sensibles.", "Feedback lokal gespeichert; keine sensiblen Daten.", "પ્રતિસાદ સ્થાનિક; સંવેદનશીલ માહિતી ન આપો.", "प्रतिक्रिया स्थानीय रूप से संग्रहित; संवेदनशील डेटा न दें।", "反馈本地保存，请勿输入敏感信息。", "フィードバックはローカル保存。機密情報は入力しないでください。"],
    "Find the highest-scoring matching region.": ["Encuentra la región con mejor puntuación.", "Trouvez la région au meilleur score.", "Region mit höchster Punktzahl finden.", "સૌથી વધુ સ્કોરવાળો મેળ ખાતો ભાગ શોધો.", "सबसे अधिक स्कोर वाला मेल क्षेत्र खोजें।", "查找最高得分的匹配区域。", "最高スコアの一致領域を探す。"],
    "Find the percentage of G and C bases.": ["Calcula el porcentaje de G y C.", "Calculez le pourcentage de G et C.", "Anteil von G und C bestimmen.", "G અને C બેઝની ટકાવારી શોધો.", "G और C क्षार का प्रतिशत निकालें।", "计算G和C碱基百分比。", "GとC塩基の割合を求める。"],
    "Frame": ["Marco", "Cadre", "Leserahmen", "ફ્રેમ", "फ्रेम", "阅读框", "読み枠"],
    "Free Resource": ["Recurso gratuito", "Ressource gratuite", "Kostenlose Ressource", "મફત સાધન", "मुफ़्त संसाधन", "免费资源", "無料リソース"],
    "Frequently asked questions illustration": ["Preguntas frecuentes — Ilustración", "FAQ — Illustration", "Häufige Fragen — Abbildung", "વારંવાર પૂછાતા પ્રશ્નો — ચિત્ર", "अक्सर पूछे जाने वाले प्रश्न — चित्र", "常见问题 — 示意图", "よくある質問 — 図"],
    "Full Name": ["Nombre completo", "Nom complet", "Vollständiger Name", "પૂરું નામ", "पूरा नाम", "全名", "氏名"],
    "GC Content": ["Contenido GC", "Teneur en GC", "GC-Gehalt", "GC સામગ્રી", "GC सामग्री", "GC含量", "GC含量"],
    "GC content illustration": ["Contenido GC — Ilustración", "Teneur en GC — Illustration", "GC-Gehalt — Abbildung", "GC સામગ્રી — ચિત્ર", "GC सामग्री — चित्र", "GC含量 — 示意图", "GC含量 — 図"],
    "Gene": ["Gen", "Gène", "Gen", "જીન", "जीन", "基因", "遺伝子"],
    "Gene Expression Color-Coded Table": ["Tabla coloreada de expresión génica", "Tableau coloré de l’expression génique", "Farbige Genexpressionstabelle", "જીન અભિવ્યક્તિ રંગીન કોષ્ટક", "जीन अभिव्यक्ति रंगीन तालिका", "基因表达颜色表", "遺伝子発現色分け表"],
    "Gene Expression Data": ["Datos de expresión génica", "Données d’expression génique", "Genexpressionsdaten", "જીન અભિવ્યક્તિ ડેટા", "जीन अभिव्यक्ति डेटा", "基因表达数据", "遺伝子発現データ"],
    "Gene Expression Visualization": ["Visualización de expresión génica", "Visualisation de l’expression génique", "Genexpressionsvisualisierung", "જીન અભિવ્યક્તિ દૃશ્ય", "जीन अभिव्यक्ति दृश्यांकन", "基因表达可视化", "遺伝子発現の可視化"],
    "Gene Finding": ["Búsqueda de genes", "Recherche de gènes", "Gensuche", "જીન શોધ", "जीन खोज", "基因查找", "遺伝子探索"],
    "Gene finding illustration": ["Búsqueda de genes — Ilustración", "Recherche de gènes — Illustration", "Gensuche — Abbildung", "જીન શોધ — ચિત્ર", "जीन खोज — चित्र", "基因查找 — 示意图", "遺伝子探索 — 図"],
    "Get Started": ["Empezar", "Commencer", "Loslegen", "શરૂ કરો", "शुरू करें", "开始使用", "始める"],
    "Global Alignment": ["Alineación global", "Alignement global", "Globales Alignment", "વૈશ્વિક ગોઠવણી", "वैश्विक संरेखण", "全局比对", "全体アラインメント"],
    "Global Sequence Alignment": ["Alineación global", "Alignement global", "Globales Alignment", "વૈશ્વિક ગોઠવણી", "वैश्विक संरेखण", "全局比对", "全体アラインメント"],
    "Global alignment illustration": ["Alineación global — Ilustración", "Alignement global — Illustration", "Globales Alignment — Abbildung", "વૈશ્વિક ગોઠવણી — ચિત્ર", "वैश्विक संरेखण — चित्र", "全局比对 — 示意图", "全体アラインメント — 図"],
    "Hamming Distance": ["Distancia de Hamming", "Distance de Hamming", "Hamming-Distanz", "હેમિંગ અંતર", "हैमिंग दूरी", "汉明距离", "ハミング距離"],
    "Hamming distance illustration": ["Distancia de Hamming — Ilustración", "Distance de Hamming — Illustration", "Hamming-Distanz — Abbildung", "હેમિંગ અંતર — ચિત્ર", "हैमिंग दूरी — चित्र", "汉明距离 — 示意图", "ハミング距離 — 図"],
    "Heuristic matching-block similarity, averaged in both directions. It is not percent sequence identity; use Global or Local Alignment for scored biological alignments.": ["Similitud heurística simétrica; no identidad porcentual. Usa alineación global o local para puntuaciones biológicas.", "Similarité heuristique symétrique, pas un pourcentage d’identité. Utilisez les alignements global/local pour un score biologique.", "Symmetrische heuristische Ähnlichkeit, keine Prozentidentität. Für biologische Scores globales/lokales Alignment nutzen.", "સમમિત હ્યુરિસ્ટિક સમાનતા; ઓળખ ટકા નહીં. જૈવિક સ્કોર માટે વૈશ્વિક/સ્થાનિક ગોઠવણી.", "सममित अनुमानित समानता, प्रतिशत पहचान नहीं। जैविक स्कोर के लिए वैश्विक/स्थानीय संरेखण।", "双向平均启发式块相似度，并非序列一致率。生物学评分请用全局或局部比对。", "双方向平均のヒューリスティック類似度であり一致率ではありません。生物学的スコアは全体・局所アラインメントを使用。"],
    "Home": ["Inicio", "Accueil", "Startseite", "હોમ", "होम", "首页", "ホーム"],
    "Illustration": ["Ilustración", "Illustration", "Abbildung", "ચિત્ર", "चित्र", "示意图", "図"],
    "Illustrative bioinformatics research workflow": ["Flujo ilustrativo de investigación bioinformática", "Flux de recherche bioinformatique illustratif", "Beispielhafter Bioinformatik-Forschungsablauf", "બાયોઇન્ફોર્મેટિક્સ સંશોધન પ્રક્રિયા ચિત્ર", "जैवसूचना विज्ञान शोध कार्यप्रवाह चित्र", "生物信息学研究流程示意", "バイオ情報研究ワークフロー例"],
    "Illustrative sample certificate — not a credential held by this app": ["Certificado ilustrativo, no obtenido por esta app", "Exemple de certificat, non détenu par cette application", "Musterzertifikat, kein Nachweis dieser App", "નમૂના પ્રમાણપત્ર, આ એપનું પ્રમાણપત્ર નહીં", "नमूना प्रमाणपत्र, इस ऐप का प्रमाणपत्र नहीं", "证书示例，非本应用取得的资质", "証明書の例。本アプリの認証ではありません。"],
    "Initial Protein Concentration": ["Concentración inicial de proteína", "Concentration initiale de protéine", "Anfängliche Proteinkonzentration", "પ્રારંભિક પ્રોટીન સાંદ્રતા", "प्रारंभिक प्रोटीन सांद्रता", "初始蛋白质浓度", "初期タンパク質濃度"],
    "Input strand (written 5′→3′)": ["Hebra de entrada (5′→3′)", "Brin d’entrée (5′→3′)", "Eingabestrang (5′→3′)", "ઇનપુટ સ્ટ્રાન્ડ (5′→3′)", "इनपुट स्ट्रैंड (5′→3′)", "输入链（5′→3′）", "入力鎖（5′→3′）"],
    "Inspect candidate ORF": ["Inspeccionar ORF candidato", "Examiner l’ORF candidat", "Kandidaten-ORF ansehen", "સંભવિત ORF તપાસો", "संभावित ORF देखें", "检查候选ORF", "候補ORFを確認"],
    "Instagram": ["Instagram", "Instagram", "Instagram", "Instagram", "Instagram", "Instagram", "Instagram"],
    "Interactive Page": ["Página interactiva", "Page interactive", "Interaktive Seite", "ઇન્ટરેક્ટિવ પૃષ્ઠ", "इंटरैक्टिव पृष्ठ", "交互页面", "対話型ページ"],
    "Invalid sequence. Use only the allowed bases; no FASTA headers.": ["Secuencia inválida; solo bases permitidas, sin encabezados FASTA.", "Séquence invalide ; bases autorisées uniquement, sans en-tête FASTA.", "Ungültige Sequenz; nur erlaubte Basen, keine FASTA-Header.", "અમાન્ય ક્રમ; માન્ય બેઝ જ, FASTA હેડર નહીં.", "अमान्य अनुक्रम; केवल अनुमत क्षार, FASTA हेडर नहीं।", "序列无效；仅允许指定碱基，不允许FASTA标题。", "無効な配列。許可塩基のみ、FASTAヘッダー不可。"],
    "Invalid username or password.": ["Usuario o contraseña incorrectos.", "Identifiant ou mot de passe incorrect.", "Benutzername oder Passwort ungültig.", "અમાન્ય નામ કે પાસવર્ડ.", "अमान्य उपयोगकर्ता नाम या पासवर्ड।", "用户名或密码无效。", "ユーザー名またはパスワードが無効。"],
    "K-mer": ["K-mer", "K-mer", "K-mer", "K-mer", "K-mer", "K-mer", "K-mer"],
    "K-mer Analysis": ["Análisis k-mer", "Analyse k-mer", "K-mer-Analyse", "k-mer વિશ્લેષણ", "k-mer विश्लेषण", "k-mer分析", "k-mer解析"],
    "K-mer analysis illustration": ["Análisis k-mer — Ilustración", "Analyse k-mer — Illustration", "K-mer-Analyse — Abbildung", "k-mer વિશ્લેષણ — ચિત્ર", "k-mer विश्लेषण — चित्र", "k-mer分析 — 示意图", "k-mer解析 — 図"],
    "Lead Magnet": ["Recurso gratuito", "Ressource gratuite", "Kostenlose Ressource", "મફત સાધન", "मुफ़्त संसाधन", "免费资源", "無料リソース"],
    "Learn More": ["Más información", "En savoir plus", "Mehr erfahren", "વધુ જાણો", "अधिक जानें", "了解更多", "詳細を学ぶ"],
    "Length (nt)": ["Longitud (nt)", "Longueur (nt)", "Länge (nt)", "લંબાઈ (nt)", "लंबाई (nt)", "长度（nt）", "長さ（nt）"],
    "LinkedIn": ["LinkedIn", "LinkedIn", "LinkedIn", "LinkedIn", "LinkedIn", "LinkedIn", "LinkedIn"],
    "Local Alignment": ["Alineación local", "Alignement local", "Lokales Alignment", "સ્થાનિક ગોઠવણી", "स्थानीय संरेखण", "局部比对", "局所アラインメント"],
    "Local Sequence Alignment": ["Alineación local", "Alignement local", "Lokales Alignment", "સ્થાનિક ગોઠવણી", "स्थानीय संरेखण", "局部比对", "局所アラインメント"],
    "Local account database is unavailable.": ["Base de datos local no disponible.", "Base de données locale indisponible.", "Lokale Kontodatenbank nicht verfügbar.", "સ્થાનિક ખાતા ડેટાબેઝ ઉપલબ્ધ નથી.", "स्थानीय खाता डेटाबेस उपलब्ध नहीं।", "本地账户数据库不可用。", "ローカルアカウントDBが利用できません。"],
    "Local alignment illustration": ["Alineación local — Ilustración", "Alignement local — Illustration", "Lokales Alignment — Abbildung", "સ્થાનિક ગોઠવણી — ચિત્ર", "स्थानीय संरेखण — चित्र", "局部比对 — 示意图", "局所アラインメント — 図"],
    "Local demo accounts. Do not reuse a real account password.": ["Cuentas de demostración; no reutilices contraseñas reales.", "Comptes démo locaux ; ne réutilisez pas un vrai mot de passe.", "Lokale Demokonten; keine echten Passwörter wiederverwenden.", "સ્થાનિક ડેમો ખાતાં; વાસ્તવિક પાસવર્ડ ફરી ન વાપરો.", "स्थानीय डेमो खाते; असली पासवर्ड पुनः उपयोग न करें।", "本地演示账户，请勿重复使用真实密码。", "ローカルデモ用。実際のパスワードを使い回さないでください。"],
    "Locate candidate open reading frames, not confirmed genes.": ["Localiza marcos abiertos candidatos, no genes confirmados.", "Repérez des cadres ouverts candidats, pas des gènes confirmés.", "Kandidaten-ORFs finden, keine bestätigten Gene.", "સંભવિત ORF શોધો, પુષ્ટિ જીન નહીં.", "संभावित ORF खोजें, पुष्टि किए जीन नहीं।", "定位候选开放阅读框，而非确认基因。", "候補ORFを検出。確定遺伝子ではありません。"],
    "Log out": ["Cerrar sesión", "Se déconnecter", "Abmelden", "લોગ આઉટ", "लॉग आउट", "退出登录", "ログアウト"],
    "Login": ["Iniciar sesión", "Connexion", "Anmelden", "લોગ ઇન", "लॉग इन", "登录", "ログイン"],
    "Match +2, mismatch −1, gap open −2, gap extension −0.5. Shows one optimal alignment. Limit: 2,000 bases per input.": ["Coincidencia +2, diferencia −1, apertura −2, extensión −0.5. Una alineación óptima. Límite: 2000 bases.", "Match +2, différence −1, ouverture −2, extension −0,5. Un alignement optimal. Limite 2000 bases.", "Match +2, Mismatch −1, Lücke öffnen −2, verlängern −0,5. Ein Optimum; max. 2000 Basen.", "મેળ +2, તફાવત −1, ગેપ −2, વિસ્તરણ −0.5. એક શ્રેષ્ઠ ગોઠવણી; 2000 બેઝ મર્યાદા.", "मेल +2, बेमेल −1, गैप खोलना −2, विस्तार −0.5। एक सर्वोत्तम संरेखण; 2000 क्षार सीमा।", "匹配+2，不匹配−1，开缺口−2，延伸−0.5。显示一个最优比对，每条最多2000碱基。", "一致+2、不一致−1、ギャップ開始−2、延長−0.5。最適解1件、各2000塩基まで。"],
    "Message saved locally.": ["Mensaje guardado localmente.", "Message enregistré localement.", "Nachricht lokal gespeichert.", "સંદેશ સ્થાનિક સેવ થયો.", "संदेश स्थानीय रूप से सहेजा गया।", "消息已本地保存。", "メッセージをローカル保存しました。"],
    "Messages are saved in the local app database. No email is sent.": ["Mensajes guardados localmente; no se envía correo.", "Messages enregistrés localement ; aucun e-mail envoyé.", "Nachrichten lokal gespeichert, keine E-Mail gesendet.", "સંદેશ સ્થાનિક ડેટાબેઝમાં; ઇમેઇલ મોકલાતો નથી.", "संदेश स्थानीय डेटाबेस में; ईमेल नहीं भेजा जाता।", "消息本地保存，不发送邮件。", "ローカルDBに保存し、メールは送信しません。"],
    "Molecular Diffusion Simulation (Random Walk)": ["Simulación de difusión molecular (paseo aleatorio)", "Simulation de diffusion moléculaire (marche aléatoire)", "Molekulare Diffusion (Zufallsbewegung)", "અણુ પ્રસરણ સિમ્યુલેશન (રેન્ડમ વૉક)", "आणविक प्रसार सिमुलेशन (रैंडम वॉक)", "分子扩散模拟（随机游走）", "分子拡散シミュレーション（ランダムウォーク）"],
    "Newsletter": ["Boletín", "Newsletter", "Newsletter", "સમાચારપત્ર", "न्यूज़लेटर", "通讯", "ニュースレター"],
    "Newsletter Signup": ["Suscripción al boletín", "Inscription à la newsletter", "Newsletter abonnieren", "સમાચારપત્ર નોંધણી", "न्यूज़लेटर सदस्यता", "订阅通讯", "ニュースレター登録"],
    "Newsletter preference saved locally.": ["Suscripción guardada localmente.", "Préférence enregistrée localement.", "Newsletter-Einstellung lokal gespeichert.", "સમાચારપત્ર પસંદગી સ્થાનિક સેવ થઈ.", "न्यूज़लेटर पसंद स्थानीय रूप से सहेजी गई।", "订阅偏好已本地保存。", "購読設定をローカル保存しました。"],
    "No certifications or partnerships have been verified for this educational project.": ["No hay certificaciones ni alianzas verificadas.", "Aucune certification ni aucun partenariat vérifié.", "Keine verifizierten Zertifizierungen oder Partnerschaften.", "કોઈ ચકાસેલ પ્રમાણપત્ર કે ભાગીદારી નથી.", "कोई सत्यापित प्रमाणपत्र या साझेदारी नहीं।", "本项目无已验证认证或合作。", "本プロジェクトに確認済みの認証・提携はありません。"],
    "No complete ATG-to-stop open reading frames were found.": ["No se encontraron marcos ATG a parada completos.", "Aucun cadre complet ATG jusqu’au stop trouvé.", "Keine vollständigen ATG-bis-Stopp-ORFs gefunden.", "સંપૂર્ણ ATG થી સ્ટોપ ORF મળ્યો નહીં.", "पूर्ण ATG से स्टॉप ORF नहीं मिला।", "未找到完整ATG至终止密码子的开放阅读框。", "完全なATGから終止までのORFがありません。"],
    "No matching pages.": ["No hay páginas coincidentes.", "Aucune page correspondante.", "Keine passenden Seiten.", "મેળ ખાતા પૃષ્ઠ નથી.", "कोई मेल खाता पृष्ठ नहीं।", "无匹配页面。", "一致するページがありません。"],
    "No positive-scoring local alignment was found.": ["No hay alineación local con puntuación positiva.", "Aucun alignement local de score positif.", "Kein lokales Alignment mit positivem Score.", "ધન સ્કોરવાળી સ્થાનિક ગોઠવણી નથી.", "धनात्मक स्कोर वाला स्थानीय संरेखण नहीं।", "未找到正得分的局部比对。", "正スコアの局所アラインメントなし。"],
    "No subscription found for that email.": ["No hay suscripción con ese correo.", "Aucun abonnement pour cet e-mail.", "Kein Abonnement für diese E-Mail.", "આ ઇમેઇલ માટે સબ્સ્ક્રિપ્શન નથી.", "इस ईमेल की सदस्यता नहीं मिली।", "该邮箱无订阅记录。", "そのメールの購読がありません。"],
    "No verified user testimonials or published case studies have been supplied.": ["No se han proporcionado testimonios verificados ni estudios publicados.", "Aucun témoignage vérifié ni étude publiée fourni.", "Keine verifizierten Bewertungen oder publizierten Fallstudien.", "ચકાસેલ પ્રશંસાપત્ર કે પ્રકાશિત કેસ સ્ટડી નથી.", "सत्यापित प्रशंसापत्र या प्रकाशित केस स्टडी नहीं।", "未提供经核实的评价或发表案例。", "確認済みの利用者の声や公表事例はありません。"],
    "Nucleotide Count": ["Recuento de nucleótidos", "Comptage des nucléotides", "Nukleotidzählung", "ન્યુક્લિયોટાઇડ ગણતરી", "न्यूक्लियोटाइड गिनती", "核苷酸计数", "ヌクレオチド計数"],
    "Nucleotide count illustration": ["Recuento de nucleótidos — Ilustración", "Comptage des nucléotides — Illustration", "Nukleotidzählung — Abbildung", "ન્યુક્લિયોટાઇડ ગણતરી — ચિત્ર", "न्यूक्लियोटाइड गिनती — चित्र", "核苷酸计数 — 示意图", "ヌクレオチド計数 — 図"],
    "Number of Conditions": ["Número de condiciones", "Nombre de conditions", "Anzahl Bedingungen", "સ્થિતિઓની સંખ્યા", "स्थितियों की संख्या", "条件数", "条件数"],
    "Number of Genes": ["Número de genes", "Nombre de gènes", "Anzahl Gene", "જીનની સંખ્યા", "जीन की संख्या", "基因数", "遺伝子数"],
    "Number of clusters": ["Número de grupos", "Nombre de groupes", "Anzahl Cluster", "ક્લસ્ટરની સંખ્યા", "क्लस्टर की संख्या", "聚类数", "クラスタ数"],
    "Number of steps": ["Número de pasos", "Nombre de pas", "Anzahl Schritte", "પગલાંની સંખ્યા", "चरणों की संख्या", "步数", "ステップ数"],
    "Open Snapchat Web": ["Abrir Snapchat Web", "Ouvrir Snapchat Web", "Snapchat Web öffnen", "Snapchat Web ખોલો", "Snapchat Web खोलें", "打开Snapchat网页版", "Snapchat Webを開く"],
    "Page not found.": ["Página no encontrada.", "Page introuvable.", "Seite nicht gefunden.", "પૃષ્ઠ મળ્યું નહીં.", "पृष्ठ नहीं मिला।", "页面未找到。", "ページが見つかりません。"],
    "Password": ["Contraseña", "Mot de passe", "Passwort", "પાસવર્ડ", "पासवर्ड", "密码", "パスワード"],
    "Passwords do not match.": ["Las contraseñas no coinciden.", "Les mots de passe ne correspondent pas.", "Passwörter stimmen nicht überein.", "પાસવર્ડ મેળ ખાતા નથી.", "पासवर्ड मेल नहीं खाते।", "密码不一致。", "パスワードが一致しません。"],
    "Please enter a valid email address.": ["Introduce un correo válido.", "Entrez un e-mail valide.", "Gültige E-Mail eingeben.", "માન્ય ઇમેઇલ દાખલ કરો.", "मान्य ईमेल दर्ज करें।", "请输入有效邮箱。", "有効なメールを入力してください。"],
    "Privacy": ["Privacidad", "Confidentialité", "Datenschutz", "ગોપનીયતા", "गोपनीयता", "隐私", "プライバシー"],
    "Privacy Policy": ["Política de privacidad", "Politique de confidentialité", "Datenschutzerklärung", "ગોપનીયતા નીતિ", "गोपनीयता नीति", "隐私政策", "プライバシーポリシー"],
    "Privacy illustration": ["Privacidad — Ilustración", "Confidentialité — Illustration", "Datenschutz — Abbildung", "ગોપનીયતા — ચિત્ર", "गोपनीयता — चित्र", "隐私 — 示意图", "プライバシー — 図"],
    "Protein Concentration Over Time": ["Concentración de proteína en el tiempo", "Concentration protéique au fil du temps", "Proteinkonzentration im Zeitverlauf", "સમય સાથે પ્રોટીન સાંદ્રતા", "समय के साथ प्रोटीन सांद्रता", "蛋白质浓度随时间变化", "タンパク質濃度の時間変化"],
    "Protein Concentration vs. Time": ["Concentración de proteína vs. tiempo", "Concentration protéique selon le temps", "Proteinkonzentration gegen Zeit", "પ્રોટીન સાંદ્રતા વિરુદ્ધ સમય", "प्रोटीन सांद्रता बनाम समय", "蛋白浓度与时间", "タンパク質濃度対時間"],
    "Provide a name, valid email, and message.": ["Indica nombre, correo válido y mensaje.", "Indiquez nom, e-mail valide et message.", "Name, gültige E-Mail und Nachricht eingeben.", "નામ, માન્ય ઇમેઇલ અને સંદેશ આપો.", "नाम, मान्य ईमेल और संदेश दें।", "填写姓名、有效邮箱和消息。", "名前、有効なメール、メッセージを入力。"],
    "RNA sequence (5′→3′)": ["Secuencia ARN (5′→3′)", "Séquence ARN (5′→3′)", "RNA-Sequenz (5′→3′)", "આરએનએ ક્રમ (5′→3′)", "आरएनए अनुक्रम (5′→3′)", "RNA序列（5′→3′）", "RNA配列（5′→3′）"],
    "Random Walk Simulation of Molecule Diffusion": ["Paseo aleatorio de difusión molecular", "Marche aléatoire de diffusion moléculaire", "Zufallsbewegung der Moleküldiffusion", "અણુ પ્રસરણ રેન્ડમ વૉક", "अणु प्रसार रैंडम वॉक", "分子扩散随机游走", "分子拡散ランダムウォーク"],
    "Reading frame": ["Marco de lectura", "Cadre de lecture", "Leserahmen", "રીડિંગ ફ્રેમ", "रीडिंग फ्रेम", "阅读框", "読み枠"],
    "Reading frame must be 1, 2 or 3.": ["Marco de lectura: 1, 2 o 3.", "Cadre de lecture : 1, 2 ou 3.", "Leserahmen: 1, 2 oder 3.", "ફ્રેમ 1, 2 કે 3 હોવી જોઈએ.", "फ्रेम 1, 2 या 3 होनी चाहिए।", "阅读框必须为1、2或3。", "読み枠は1、2、3のいずれか。"],
    "Removes the address from the local demo subscription list.": ["Quita el correo de la lista local.", "Retire l’adresse de la liste locale.", "Adresse aus lokaler Demoliste entfernen.", "સ્થાનિક યાદીમાંથી ઇમેઇલ દૂર કરે છે.", "स्थानीय डेमो सूची से पता हटाता है।", "从本地演示订阅列表移除邮箱。", "ローカル購読リストからアドレスを削除。"],
    "Reverse Complement": ["Complemento inverso", "Complément inverse", "Reverse Komplement", "વિપરીત પૂરક", "रिवर्स कॉम्प्लीमेंट", "反向互补", "逆相補配列"],
    "Reverse DNA and swap complementary bases.": ["Invierte el ADN y cambia bases complementarias.", "Inversez l’ADN et échangez les bases complémentaires.", "DNA umkehren und komplementäre Basen tauschen.", "ડીએનએ ઊલટાવી પૂરક બેઝ બદલો.", "डीएनए उलटें और पूरक क्षार बदलें।", "反转DNA并替换互补碱基。", "DNAを逆順にし相補塩基に置換。"],
    "Reverse complement illustration": ["Complemento inverso — Ilustración", "Complément inverse — Illustration", "Reverse Komplement — Abbildung", "વિપરીત પૂરક — ચિત્ર", "रिवर्स कॉम्प्लीमेंट — चित्र", "反向互补 — 示意图", "逆相補配列 — 図"],
    "Rule-based educational helper, not a generative AI model.": ["Asistente educativo por reglas, no IA generativa.", "Assistant éducatif à règles, pas d’IA générative.", "Regelbasierter Lernhelfer, keine generative KI.", "નિયમ આધારિત શૈક્ષણિક મદદ, જનરેટિવ AI નહીં.", "नियम-आधारित शिक्षक, जनरेटिव AI नहीं।", "基于规则的教学助手，不是生成式AI。", "ルールベースの教育支援。生成AIではありません。"],
    "Run sample": ["Ejecutar ejemplo", "Exécuter l’exemple", "Beispiel ausführen", "નમૂનો ચલાવો", "नमूना चलाएँ", "运行示例", "サンプルを実行"],
    "Search pages": ["Buscar páginas", "Rechercher des pages", "Seiten suchen", "પૃષ્ઠો શોધો", "पृष्ठ खोजें", "搜索页面", "ページを検索"],
    "Security": ["Seguridad", "Sécurité", "Sicherheit", "સુરક્ષા", "सुरक्षा", "安全", "セキュリティ"],
    "Security Page": ["Seguridad", "Sécurité", "Sicherheit", "સુરક્ષા", "सुरक्षा", "安全", "セキュリティ"],
    "Security illustration": ["Seguridad — Ilustración", "Sécurité — Illustration", "Sicherheit — Abbildung", "સુરક્ષા — ચિત્ર", "सुरक्षा — चित्र", "安全 — 示意图", "セキュリティ — 図"],
    "Select Gene": ["Seleccionar gen", "Sélectionner un gène", "Gen auswählen", "જીન પસંદ કરો", "जीन चुनें", "选择基因", "遺伝子を選択"],
    "Select a page:": ["Selecciona una página:", "Sélectionnez une page :", "Seite auswählen:", "પૃષ્ઠ પસંદ કરો:", "पृष्ठ चुनें:", "选择页面：", "ページを選択："],
    "Sequence Alignment": ["Alineación de secuencias", "Alignement de séquences", "Sequenzalignment", "ક્રમ ગોઠવણી", "अनुक्रम संरेखण", "序列比对", "配列アラインメント"],
    "Sequence Alignment — similarity": ["Alineación — similitud", "Alignement — similarité", "Alignment — Ähnlichkeit", "ક્રમ ગોઠવણી — સમાનતા", "अनुक्रम संरेखण — समानता", "序列比对—相似度", "配列アラインメント — 類似度"],
    "Sequence analysis": ["Análisis de secuencias", "Analyse de séquences", "Sequenzanalyse", "ક્રમ વિશ્લેષણ", "अनुक्रम विश्लेषण", "序列分析", "配列解析"],
    "Sequence analysis is processed by the server and is not intentionally saved.": ["El servidor procesa secuencias sin guardarlas intencionadamente.", "Le serveur traite les séquences sans les enregistrer volontairement.", "Der Server verarbeitet Sequenzen ohne beabsichtigte Speicherung.", "સર્વર ક્રમ વિશ્લેષણ કરે છે; ઇરાદાપૂર્વક સેવ નથી.", "सर्वर अनुक्रम विश्लेषण करता है और जानबूझकर सहेजता नहीं।", "服务器处理序列分析，应用不会主动保存。", "サーバーが配列を処理し、アプリは意図的に保存しません。"],
    "Sequence exceeds the allowed length.": ["Secuencia demasiado larga.", "Séquence trop longue.", "Sequenz zu lang.", "ક્રમ ખૂબ લાંબો છે.", "अनुक्रम बहुत लंबा है।", "序列超过允许长度。", "配列が長すぎます。"],
    "Sequence similarity illustration": ["Alineación de secuencias — Ilustración", "Alignement de séquences — Illustration", "Sequenzalignment — Abbildung", "ક્રમ ગોઠવણી — ચિત્ર", "अनुक्रम संरेखण — चित्र", "序列比对 — 示意图", "配列アラインメント — 図"],
    "Sequence similarity ratio": ["Proporción de similitud", "Taux de similarité", "Sequenzähnlichkeit", "ક્રમ સમાનતા ગુણોત્તર", "अनुक्रम समानता अनुपात", "序列相似度", "配列類似度"],
    "Sequences must have the same length for Hamming distance.": ["La distancia de Hamming requiere igual longitud.", "La distance de Hamming exige la même longueur.", "Hamming-Distanz erfordert gleiche Länge.", "હેમિંગ અંતર માટે સમાન લંબાઈ જરૂરી.", "हैमिंग दूरी के लिए समान लंबाई आवश्यक।", "汉明距离要求序列等长。", "ハミング距離には同じ長さが必要。"],
    "Share this app": ["Compartir aplicación", "Partager l’application", "App teilen", "એપ શેર કરો", "ऐप साझा करें", "分享应用", "アプリを共有"],
    "Share your thoughts": ["Comparte tus comentarios", "Partagez vos commentaires", "Feedback teilen", "વિચાર શેર કરો", "अपने विचार साझा करें", "分享想法", "感想を共有"],
    "Sharing is available after public HTTPS deployment.": ["Disponible al desplegar con HTTPS público.", "Disponible après déploiement HTTPS public.", "Teilen nach öffentlicher HTTPS-Bereitstellung.", "જાહેર HTTPS ડિપ્લોય પછી શેર કરી શકો છો.", "सार्वजनिक HTTPS पर डिप्लॉय होने पर साझा करें।", "公开HTTPS部署后可分享。", "公開HTTPSデプロイ後に共有できます。"],
    "Short Bio (optional)": ["Biografía breve (opcional)", "Courte bio (facultatif)", "Kurzbiografie (optional)", "ટૂંકી ઓળખ (વૈકલ્પિક)", "संक्षिप्त परिचय (वैकल्पिक)", "简短简介（可选）", "短い自己紹介（任意）"],
    "Sign Up": ["Registrarse", "S’inscrire", "Registrieren", "નોંધણી કરો", "साइन अप", "注册", "登録"],
    "Signed in as": ["Sesión iniciada como", "Connecté en tant que", "Angemeldet als", "લોગ ઇન થયેલ", "लॉग इन हैं", "已登录为", "ログイン中："],
    "Signup Page": ["Registrarse", "S’inscrire", "Registrieren", "નોંધણી કરો", "साइन अप", "注册", "登録"],
    "Simulated Gene Expression Clustering": ["Agrupación de expresión génica simulada", "Classification d’expression génique simulée", "Simuliertes Genexpressions-Clustering", "કૃત્રિમ જીન અભિવ્યક્તિ ક્લસ્ટરિંગ", "सिमुलेटेड जीन अभिव्यक्ति क्लस्टरिंग", "模拟基因表达聚类", "模擬遺伝子発現クラスタリング"],
    "Snapchat": ["Snapchat", "Snapchat", "Snapchat", "Snapchat", "Snapchat", "Snapchat", "Snapchat"],
    "Start": ["Inicio", "Début", "Start", "શરૂઆત", "आरंभ", "起点", "開始"],
    "Step size (movement per step)": ["Tamaño del paso", "Taille du pas", "Schrittgröße", "પગલાનું કદ", "चरण आकार", "步长", "ステップ幅"],
    "Stop (inclusive)": ["Fin (inclusive)", "Fin (incluse)", "Ende (inklusiv)", "અંત (સમાવેશક)", "अंत (समावेशी)", "终点（含）", "終点（含む）"],
    "Stores an opt-in locally. No newsletter delivery service is connected.": ["Guarda el consentimiento localmente; no envía boletines.", "Consentement local ; aucun service d’envoi connecté.", "Einwilligung lokal; kein Newsletter-Versand.", "સ્થાનિક મંજૂરી સેવ; મોકલવાની સેવા નથી.", "स्थानीय सहमति; न्यूज़लेटर भेजने की सेवा नहीं।", "仅本地保存订阅，未接入发送服务。", "購読同意はローカル保存。配信サービス未接続。"],
    "Submit": ["Enviar", "Envoyer", "Absenden", "મોકલો", "भेजें", "提交", "送信"],
    "Submit Feedback": ["Enviar comentarios", "Envoyer le commentaire", "Feedback absenden", "પ્રતિસાદ મોકલો", "प्रतिक्रिया भेजें", "提交反馈", "フィードバック送信"],
    "Subscribe": ["Suscribirse", "S’abonner", "Abonnieren", "સબ્સ્ક્રાઇબ કરો", "सदस्यता लें", "订阅", "購読"],
    "Subscription removed.": ["Suscripción eliminada.", "Abonnement supprimé.", "Abonnement entfernt.", "સબ્સ્ક્રિપ્શન દૂર થયું.", "सदस्यता हटाई गई।", "已取消订阅。", "購読を解除しました。"],
    "Template strand": ["Hebra molde", "Brin matrice", "Matrizenstrang", "ટેમ્પલેટ સ્ટ્રાન્ડ", "टेम्पलेट स्ट्रैंड", "模板链", "鋳型鎖"],
    "Terms illustration": ["Condiciones de uso — Ilustración", "Conditions d’utilisation — Illustration", "Nutzungsbedingungen — Abbildung", "ઉપયોગની શરતો — ચિત્ર", "उपयोग की शर्तें — चित्र", "使用条款 — 示意图", "利用条件 — 図"],
    "Terms of Service": ["Términos del servicio", "Conditions de service", "Nutzungsbedingungen", "સેવાની શરતો", "सेवा की शर्तें", "服务条款", "利用規約"],
    "Terms of Use": ["Condiciones de uso", "Conditions d’utilisation", "Nutzungsbedingungen", "ઉપયોગની શરતો", "उपयोग की शर्तें", "使用条款", "利用条件"],
    "Testimonials & Case Studies": ["Testimonios y casos", "Témoignages et études de cas", "Bewertungen und Fallstudien", "પ્રશંસાપત્રો અને કેસ સ્ટડી", "प्रशंसापत्र और केस स्टडी", "用户评价与案例", "利用者の声と事例"],
    "Testimonials Page": ["Testimonios y casos", "Témoignages et études de cas", "Bewertungen und Fallstudien", "પ્રશંસાપત્રો અને કેસ સ્ટડી", "प्रशंसापत्र और केस स्टडी", "用户评价与案例", "利用者の声と事例"],
    "Thank you! Feedback saved locally.": ["Gracias. Comentarios guardados localmente.", "Merci ! Commentaire enregistré localement.", "Danke! Feedback lokal gespeichert.", "આભાર! પ્રતિસાદ સ્થાનિક સેવ થયો.", "धन्यवाद! प्रतिक्रिया स्थानीय रूप से सहेजी गई।", "感谢！反馈已本地保存。", "ありがとうございます。ローカル保存しました。"],
    "The app operator and hosting provider may access stored information or logs.": ["El operador y proveedor pueden acceder a datos o registros.", "L’opérateur et l’hébergeur peuvent accéder aux données ou journaux.", "Betreiber und Hoster können auf Daten oder Logs zugreifen.", "એપ સંચાલક અને હોસ્ટ સંગ્રહિત માહિતી કે લોગ જોઈ શકે છે.", "ऐप संचालक और होस्ट संग्रहीत जानकारी या लॉग देख सकते हैं।", "应用运营者和托管方可能访问存储信息或日志。", "運営者とホスティング事業者が保存データやログにアクセスする場合があります。"],
    "The tools accept short DNA sequences, not whole genomes.": ["Secuencias cortas, no genomas completos.", "Séquences courtes, pas de génomes complets.", "Kurze DNA-Sequenzen, keine ganzen Genome.", "ટૂંકા DNA ક્રમ, આખું જીનોમ નહીં.", "छोटे डीएनए अनुक्रम, पूरे जीनोम नहीं।", "支持短DNA序列，不支持完整基因组。", "短いDNA配列のみ、全ゲノム不可。"],
    "There is no complete codon in this frame.": ["No hay codones completos en este marco.", "Aucun codon complet dans ce cadre.", "Kein vollständiges Codon in diesem Rahmen.", "આ ફ્રેમમાં સંપૂર્ણ કોડોન નથી.", "इस फ्रेम में पूर्ण कोडॉन नहीं।", "此阅读框无完整密码子。", "この読み枠に完全なコドンはありません。"],
    "This demo is not audited or intended for sensitive or clinical data.": ["Demo sin auditoría, no apta para datos sensibles o clínicos.", "Démo non auditée, pas pour données sensibles ou cliniques.", "Nicht auditierte Demo, nicht für sensible/klinische Daten.", "ડેમો ઓડિટ થયેલ નથી; સંવેદનશીલ/ક્લિનિકલ ડેટા નહીં.", "डेमो ऑडिट नहीं हुआ; संवेदनशील या नैदानिक डेटा के लिए नहीं।", "未进行安全审计，不适用于敏感或临床数据。", "監査未実施のデモ。機密・臨床データには不適。"],
    "This educational bioinformatics project helps students explore DNA sequence analysis and comparisons.": ["Proyecto educativo para explorar análisis y comparación de ADN.", "Projet éducatif pour apprendre l’analyse et la comparaison de l’ADN.", "Lernprojekt für DNA-Analyse und -Vergleich.", "ડીએનએ વિશ્લેષણ અને સરખામણી માટે શૈક્ષણિક પ્રોજેક્ટ.", "डीएनए विश्लेषण और तुलना का शैक्षिक प्रोजेक्ट।", "帮助学生探索DNA分析和比较的教学项目。", "DNA解析と比較を学ぶ教育プロジェクト。"],
    "Title Page": ["Inicio", "Accueil", "Startseite", "હોમ", "होम", "首页", "ホーム"],
    "Trailing incomplete codon ignored.": ["Codón final incompleto omitido.", "Codon incomplet final ignoré.", "Unvollständiges Endcodon ignoriert.", "અંતનો અધૂરો કોડોન અવગણ્યો.", "अंत का अपूर्ण कोडॉन छोड़ा गया।", "忽略末尾不完整密码子。", "末尾の不完全コドンを無視。"],
    "Transcribe, translate and explore simulated gene expression.": ["Transcribe, traduce y explora expresión simulada.", "Transcrivez, traduisez et explorez l’expression simulée.", "Transkription, Translation und simulierte Genexpression.", "ટ્રાન્સક્રિપ્શન, અનુવાદ અને કૃત્રિમ જીન અભિવ્યક્તિ.", "प्रतिलेखन, अनुवाद और सिमुलेटेड जीन अभिव्यक्ति।", "转录、翻译并探索模拟基因表达。", "転写・翻訳・模擬遺伝子発現を探索。"],
    "Transcription": ["Transcripción", "Transcription", "Transkription", "ટ્રાન્સક્રિપ્શન", "प्रतिलेखन", "转录", "転写"],
    "Transcription illustration": ["Transcripción — Ilustración", "Transcription — Illustration", "Transkription — Abbildung", "ટ્રાન્સક્રિપ્શન — ચિત્ર", "प्रतिलेखन — चित्र", "转录 — 示意图", "転写 — 図"],
    "Translation": ["Traducción", "Traduction", "Translation", "અનુવાદ", "अनुवाद", "翻译", "翻訳"],
    "Translation illustration": ["Traducción — Ilustración", "Traduction — Illustration", "Translation — Abbildung", "અનુવાદ — ચિત્ર", "अनुवाद — चित्र", "翻译 — 示意图", "翻訳 — 図"],
    "Transport security and backups depend on deployment.": ["Seguridad de transporte y copias dependen del despliegue.", "Sécurité du transport et sauvegardes dépendent du déploiement.", "Transportsicherheit und Backups hängen vom Deployment ab.", "ટ્રાન્સપોર્ટ સુરક્ષા અને બેકઅપ ડિપ્લોય પર આધારિત.", "परिवहन सुरक्षा और बैकअप डिप्लॉयमेंट पर निर्भर।", "传输安全及备份取决于部署。", "通信セキュリティとバックアップはデプロイ環境に依存。"],
    "Try Free": ["Probar gratis", "Essayer gratuitement", "Kostenlos ausprobieren", "મફતમાં અજમાવો", "मुफ़्त आज़माएँ", "免费试用", "無料で試す"],
    "Try Nucleotide Count": ["Probar recuento de nucleótidos", "Essayer le comptage", "Nukleotidzählung testen", "ન્યુક્લિયોટાઇડ ગણતરી અજમાવો", "न्यूक्लियोटाइड गिनती आज़माएँ", "试用核苷酸计数", "ヌクレオチド計数を試す"],
    "Try example": ["Probar ejemplo", "Essayer l’exemple", "Beispiel testen", "નમૂનો અજમાવો", "नमूना आज़माएँ", "试用示例", "例を試す"],
    "Try for Free": ["Probar gratis", "Essayer gratuitement", "Kostenlos ausprobieren", "મફતમાં અજમાવો", "मुफ़्त आज़माएँ", "免费试用", "無料で試す"],
    "UNSUBSCRIBE HERE": ["Cancelar suscripción", "Se désabonner", "Abbestellen", "સબ્સ્ક્રિપ્શન રદ", "सदस्यता रद्द", "取消订阅", "購読解除"],
    "Unable to save subscription.": ["No se pudo guardar la suscripción.", "Impossible d’enregistrer l’abonnement.", "Abonnement konnte nicht gespeichert werden.", "સબ્સ્ક્રિપ્શન સેવ ન થયું.", "सदस्यता सहेज नहीं सके।", "无法保存订阅。", "購読を保存できません。"],
    "Unable to save the submission. Check the database permissions.": ["No se pudo guardar; revisa permisos de la base de datos.", "Impossible d’enregistrer ; vérifiez les permissions.", "Speichern fehlgeschlagen; Datenbankrechte prüfen.", "સેવ ન થયું; ડેટાબેઝ પરવાનગી તપાસો.", "सहेज नहीं सके; डेटाबेस अनुमति जाँचें।", "无法保存提交，请检查数据库权限。", "保存できません。DB権限を確認。"],
    "Unable to update subscription.": ["No se pudo actualizar la suscripción.", "Impossible de modifier l’abonnement.", "Abonnement konnte nicht geändert werden.", "સબ્સ્ક્રિપ્શન અપડેટ ન થયું.", "सदस्यता अपडेट नहीं हुई।", "无法更新订阅。", "購読を更新できません。"],
    "Unsubscribe": ["Cancelar suscripción", "Se désabonner", "Abbestellen", "સબ્સ્ક્રિપ્શન રદ", "सदस्यता रद्द", "取消订阅", "購読解除"],
    "Use only public or synthetic sequences. This is an educational demo.": ["Usa solo secuencias públicas o sintéticas. Demostración educativa.", "Séquences publiques ou synthétiques uniquement. Démo éducative.", "Nur öffentliche oder synthetische Sequenzen. Lerndemo.", "જાહેર કે કૃત્રિમ ક્રમ જ વાપરો. આ શૈક્ષણિક ડેમો છે.", "केवल सार्वजनिक या कृत्रिम अनुक्रम। यह शैक्षिक डेमो है।", "仅使用公开或合成序列。本应用为教学演示。", "公開または合成配列のみ。教育デモです。"],
    "Use only public or synthetic sequences. This is an educational demo. Verify results independently.": ["Usa secuencias públicas o sintéticas. Demo educativa; verifica resultados.", "Séquences publiques ou synthétiques. Démo éducative ; vérifiez les résultats.", "Nur öffentliche oder synthetische Sequenzen; Lerndemo. Ergebnisse unabhängig prüfen.", "જાહેર કે કૃત્રિમ ક્રમ જ; શૈક્ષણિક ડેમો. પરિણામ સ્વતંત્ર ચકાસો.", "सार्वजनिक या कृत्रिम अनुक्रम ही। शैक्षिक डेमो; परिणाम स्वतंत्र रूप से जाँचें।", "仅使用公开或合成序列；教学演示，请独立验证结果。", "公開・合成配列のみ。教育デモです。結果を独自に検証してください。"],
    "Username": ["Usuario", "Identifiant", "Benutzername", "વપરાશકર્તા નામ", "उपयोगकर्ता नाम", "用户名", "ユーザー名"],
    "Username already taken.": ["Usuario ya usado.", "Identifiant déjà pris.", "Benutzername bereits vergeben.", "નામ પહેલેથી લેવાયું.", "उपयोगकर्ता नाम पहले से लिया गया।", "用户名已被使用。", "ユーザー名は使用済みです。"],
    "Welcome to Bioinformatics Tool": ["Bienvenido a Bioinformática", "Bienvenue sur l’outil de bioinformatique", "Willkommen beim Bioinformatik-Werkzeug", "બાયોઇન્ફોર્મેટિક્સ સાધનમાં સ્વાગત", "जैवसूचना विज्ञान उपकरण में स्वागत", "欢迎使用生物信息学工具", "バイオ情報ツールへようこそ"],
    "X / Twitter": ["X / Twitter", "X / Twitter", "X / Twitter", "X / Twitter", "X / Twitter", "X / Twitter", "X / Twitter"],
    "Your Email": ["Tu correo", "Votre e-mail", "Deine E-Mail", "તમારો ઇમેઇલ", "आपका ईमेल", "您的邮箱", "メールアドレス"],
    "Your Message": ["Tu mensaje", "Votre message", "Deine Nachricht", "તમારો સંદેશ", "आपका संदेश", "您的消息", "メッセージ"],
    "Your Name": ["Tu nombre", "Votre nom", "Dein Name", "તમારું નામ", "आपका नाम", "您的姓名", "お名前"],
    "e.g. GC content": ["p. ej. contenido GC", "p. ex. teneur en GC", "z. B. GC-Gehalt", "દા.ત. GC સામગ્રી", "जैसे GC सामग्री", "如GC含量", "例：GC含量"],
    "k must be a positive whole number no larger than the sequence length.": ["k debe ser entero positivo y no superar la longitud.", "k doit être entier positif, au plus la longueur.", "k muss positiv und ganzzahlig sein, höchstens Sequenzlänge.", "k ધન પૂર્ણાંક અને ક્રમની લંબાઈથી વધુ નહીં.", "k धनात्मक पूर्णांक हो और अनुक्रम लंबाई से अधिक न हो।", "k必须为正整数且不超过序列长度。", "kは配列長以下の正整数。"],
}

# Original illustrations: embedded as short, complete string literals.
EMBEDDED_IMAGES = {
    'display_image.jpg': (
        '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'
        'MJLDeBrBHven312uYH3vT76Kh7OhaP/Z'
    ),
    'display_image1.jpg': (
        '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'
    ),
    'display_image10.png': (
        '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'
        'AAAASUVORK5CYII='
    ),
    'display_image11.png': (
        'iVBORw0KGgoAAAANSUhEUgAAAOEAAADhCAMAAAAJbSJIAAABWVBMVEX////e3t7i4uLq6ur09PTw'
        '8PDm5ub4+Pjy8vLt7e2xsbH8/Py/v7+2trbb29umpqYAAADLy8vT09PV1dWfn5+lpaXFxcXNzc2Q'
        'kJC0tLSsrKxtbW2ZmZl1dXV4eHiIiIhVVVU9PT2AgIBoaGhfX19PT09HR0eEhIQxMTEkJCQAAP//'
        '9PT/5OT/7+81NTVAQEDGxv/w8P/Z2f//jIz/YmL/cnL/AAD/p6f/0dHR0f//yMj/2trj4/8PDw8f'
        'Hx++vv+goP96ev9paf//V1elpf+0tP+Wlv//Kyv/hYX/o6OEhP//uLjp6f/u399TU/9vb/9dXf//'
        'bW3/sbGOjv8/P///PT3/SkqmppfIyLxAQOlTU+CqqriLi9A0NOgoKO6enrSRkegeHv92dsiQkL1m'
        'ZtHQtbVFReTiQkIdHe+Dg8HKc3PjYWHBh4ffUFC5ucX3FBSenuiukZHju7s2RxixAAAZaklEQVR4'
        'nO2d+X/bNrLAwVsUSIqHBFIUdViHHTu2kzhJ4xxO0hxNUnfTtN1me2zT17263W7fvt3//4dHygIw'
        'NEeOHNuNvdV82nzIMUjiK1ycwQAkZClLWcpSlrKUpSxlKUtZylLOnRgOIaEBFIw4aEI1JGpMzPCw'
        'Hk99jkTxI9JXCKX5cfE/6ZDVgyPK/zv4R18haxPSZ9OrKBVpBu8n34uL1x2TRI3Hg8AYjJrWpHM/'
        'z3Ov0yEr3e3hipKNrtjJZNzKU66TXk+fkAlJotF4JXTHq3ZzdIXeH64ab33K+xQvcVqZ2olZN2ur'
        'qy2W8w3MjtlRBgV42/N6LItqPUuhfbbmOh0yJpnXscJGlkVmj6jGFZJ47xviSPH6ZNzJCeOg70Ru'
        'M8gJBkrPc62cxIzrQ5axpmcP1VRzVpm5neW/QOL19LhlRt10SDRtfN4JoyGxfdPpdh113E9qg2Qv'
        'b4ejZFTURjVIO81RknlaN09p+Ta5H5CV7L7X0YNWttYJk/6klrfN801IdUJsSmybkJqW9yeaTgxC'
        'NSv/V6fUsjRqW7RIlCfLe94cVK3lp9QiWn4yTa3T9w2xlKUsZSlLWcpSlrKUpSwgZ/LeOrXZyb2S'
        '7trRl2wevkXxz+WtQ9rLx89KvX7saxaQB1eLf18CjfX04dGXfH7o/Ebxz51bJd3lF4dTAYlyE8we'
        'dby4N4JM8SR9S2aPIR9++uqjl/euvnp17dGn9149sl5++FIU3M6jj+Zd9vizm9cfX35Obt64tXnj'
        'xvWbN/OjF5sf3L1+49bu45vXQcrdx0cQdvVWK1KCIeuTCSVa3W2rU33QODkZl5f0i6u3n9y+9tHT'
        'Bw8+vLaz83vy5AGhT588eZr/cWcu4TNyc/PW7meXn23t3n1OviSfbd25/Jq83nxOPr9zPT8nmy9u'
        'vTioxHfmE+pdErTCbrbmOCRRiGVqpkXMnkvYKRI+Ig/v7Tx5+MXHOeGjvAW8Ik8f5O0vl/yPt+cS'
        'vibXt/Z3PyO7N2/efZHXzuebNz5/TF7f2Sc0J3qd32hra4uSzZv7ZP+IMuyxbtqL0xEbROuEqGv9'
        'tWiqd1qnR/iKPNzZ+ejT2x8+fPDwoycfX80JnxL68IsvHhaEX8y77EvyfOvzOze2Hu/e2L1OHpPn'
        '+893n13+cvP1nRv7t4oyvHv9+vW706T7t+bdJG9w9axtNUKWNlIb6s1T9HLcJveuXbv3ydN7V+kD'
        '8uB2fv7JJ+KP13bmXXaH3KWbW7tkd3/r8l2ym5/duXN38+7dzf2trc38r0A2D/e4QNK17rT/dYIT'
        'gyxlKUtZyq8mFJVTUR9TTicrFYlVVI6nDhVUHXmo2otQtRKeRlbiCqGCl+zx1PmLFSa2jqp1G1Vb'
        '5mlkpao+U8Iaqq4tCU+SlSXhO6qXhGW5IIR1318VXaUk1Fb8dZWfAELXl924JNz2fb/DTwBh4vtd'
        'MbLJZ/Z8X7oypDpa99e9qnphFFyt+hHJXH4mCcc90hzwE0A42BuKY1CGui/vLQkd36DDqPJMx695'
        '61o1h36dOMn8jL8joTsgjY74QQUhvQ8vlIS2zyQLINR8Wb8l4Vqf9Lus8sxcjWXF9Ek8Suhh9cIo'
        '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'
        'Sf4fI1ghijdf/tAAAAAASUVORK5CYII='
    ),
    'display_image12.png': (
        'iVBORw0KGgoAAAANSUhEUgAAAL4AAAEKCAMAAACbhh94AAACZFBMVEX////4+Pi5ubnPz8+Z1f+2'
        'trYAAP//wACX1v/Nzc37+/vAvLm3xM+9vb3ExMSe0/jy8vK8wcTx/////+30/P/Pv6LXwK2BgICP'
        'mqznzrVAQ3O9iGRsnr/Oi0ptvdX26KUsXZ6kVSF6yNX58tE6NHTx+P/GfEL377IsT5XZvIMvZaTT'
        'pHVrlL+mkXlubm5vdpj4wDLj4+OT2+WVlf+qzOXH8f+4xM2i0PG8qZOWorzq3MKcuNOCX0qjwemt'
        'z/qxnol5emFbg7LenmlcnbnU6PTFil/t2897amJwhKzf0JrW1sxbW/NmLj22lI7H7PH++eMnAAe2'
        'Zi5mXlvGwrVBW//t2Mvk///l3rl9TQAFJkR3jp9YTXL1/+JtWVC23/jHrqKdnZ03KiF/sf+BgYZw'
        'TzY6ZrLTqWMhO1R8qtUbKHY3c6NvcIRTLlMAAABubv+qqv9TU/8qKvg4OPext8vT0/iJxP9fhf8j'
        'Q4+neEJNjLxSptTatJxIRF55SD7ewZRRTVRRYnltmP+JbUObe3G6nFs+W4z/3a15MCqfhoxXbZY9'
        'JWQhZpBCADthITqAa4AAN3Y7AADrvpbDw/9tUtT82LoxQkx/oYqNn5ZIZGs8JTCGYWf5yo7ZzYBP'
        'al9dVoC0g0XXkACBYABAMgC9ZwBsdwBtjgAsRgCkQADTewCmbQBuUwCfd6yMuMJOT0ojVrJ+jWNK'
        'jtWXw6cWR5tkZlGNh9ZYSCBdZTVJit8uEkJyqOKeb1dhOz/e3v9wcOCfn9Bnf2OI5v+csJii19ND'
        'WUl2fDs6HBUnJCcqFDqJdVgAAFotACCKVSkCnpjAAAARzUlEQVR4nO2d/18UxxnHFzzW8U5Y4MRL'
        'kMYkSFTAM+DpRbARWoIxRLFA0BC9ENCImqh8OSKKeoZgY0xjNQokNs23Nm3T0xDzFTUJmqZp6j/V'
        '3b3d29mZZ/f2lt27PXrPD77kmZ2ZN8Ps3H7ueWaWYbKWtaxlzcHmHfP7/Ic61c4Tfn99oqvAipfX'
        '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'
    ),
    'display_image13.jpg': (
        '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'
    ),
    'display_image14.png': (
        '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'
    ),
    'display_image15.jpg': (
        '/9j/4AAQSkZJRgABAQAAAQABAAD/2wCEAAkGBw8QEBUQEBAQFRUXFRYVFRcXEBUVFRUXGhYXFxUX'
        'FxUYHSghGhomHRYXITEiJSsrLi4uFyAzODMsNygtLy4BCgoKDg0OGxAQGy0lICUtKy0vMjItLS8v'
        'LS83NS0wLS0tLS0wLi01Ny0tLS0tLS0rLy0vLS0tLS0tLS0tLS0tLf/AABEIALUBFgMBIgACEQED'
        'EQH/xAAcAAEAAQUBAQAAAAAAAAAAAAAABAIDBQYHAQj/xABLEAACAQIDBAYECgYJAgcAAAABAgMA'
        'EQQSIQUxQVEGEyIyYXEUUoGRBxUjM0JTcpKh0VSCk5Sx0iQ0YnODs8LT8LLBFzVDZHSio//EABoB'
        'AQEBAQEBAQAAAAAAAAAAAAABAgMEBQb/xAAvEQACAQIDBgUEAwEBAAAAAAAAAQIDEQQhMRIUQVGR'
        '0RNSoeHwImGxwSMygXEF/9oADAMBAAIRAxEAPwDuNKUoBSlKAUpSgFKVYxOJVLCxZj3VXVm52vpb'
        'dqbAX1NAX6VDEUz6vJkHqxgE+Rdhr7Avtr34vT1pv3iX+Ga1WyIS6VDMEq6xylv7MgBHkGUBgfE5'
        'vKrmHxQYlGBVxqVPL1lP0l8fHWx0pYXJFKUqFFK8JqL8ZQ/RYv8A3atJbzyA29tVJsXJdKiHGNwg'
        'mP7NfwZwa89Mk/RpvvQ/7lNlkuTKVE9Ot34pl/w8/wDl5quQ4yJzlV1LcVvZh5qdRSzFy/SlKhRS'
        'rOJxCxgE3JJsqgXZjyA/4AASbAXqyI5n1Z+rHqpYt+s7Aj2AC3M1bEuTKVAGEhLFM82bef6ROOXJ'
        'rcRp4iqzhXXWOZh4P8ovtJ7f/wBqWQzJlKiwYolski5H3gXurDiUbS/iCARytYmVRqxRSlKgFKUo'
        'BSlKAUpSgFKUoBSlKAUpSgLeImCKXa9gL6ak+AHE+FWcFARd3t1jWzcQo4Ip9UX9pueNeY0ZmiTg'
        'XzMPBFLD3OENS6uiJxMHhsVi5VEiy4dA1yFOFlcgZiBdxKATpyFXQ2M/SMN+5Tf71R9jZuoSwW2X'
        'Q9u9+sbNewtu3eNTgDcaC124SXA+jbT37qFsWlbF/X4f9ym/3qrwpOJhVzZZAzgMBoGR2S4BPdOX'
        'Vb7ja/GiZ9LKn0LH5Ua37d9NNN34170e+Y/xJv8AOkoGiXhJ86BiLHUMPVYGzC/EXGh4ixq11sr9'
        'xci+s47R+zHw82I+ya9hGWeQcGVH827SMfcqVLqvJkIg2fGdZLyHnIcwvzCd1T5AVKr2lRu5bClK'
        'VAKtzwI4yuisOTKCPcauUoCH6Iy/NSMP7L3kT8TmHhY2HKrqTEIWlUJluW7WZbAXJB0NvMDdV+om'
        '0dQievIo9gu7A+BCEe2tLPUmhTg0162TR30UHei7wgHPS7cz4AWkQYcJmIJ7TFjc31PL3D3VU0QL'
        'BjvAIGp3G1/4D3VTKXuuUC1+1zt7x/zhUbuVZHmHObtlAG1HM2BI32Gml6pOSdNDdSd45q3j4rVy'
        'aUKLm+8DTmTYfiapkeOFCxsqjU2Hs3D2VC53yKZoUkUpfdbUHtIfokHgaYKYspD2zqcr23XsCCPA'
        'ghrcL24VcsqZm3X7R9wH8AKjKw68EbpIifuMLaePWn3CtLSxl6k2lKVkopSlAKUpQClKUApSlAKU'
        'pQClKUBExRtLEeZZPehb/R+NS6xfSTaEGHgMk0qx2IyE3N3BzKAqgk7tQOF6w6fCLssgEzuDYXHU'
        'Skjw0W3urrGlOSvFNnN1Ixdm0S8HgniQRtgkkILdvNF2rsSD2tePGo4xIbO64Dsws6uAYCGKqCRu'
        'ubX4Eai1Wcf022RIgSaWTKwDC8GIW44EEKCRWLj270cUWVmA1NgmKA1OpsBzrXgVfK+jM+LT8y6o'
        '2PDOZEWRNnRlWUMpzw6gi4/jXsmzsYuCEWGkjhmzFgSodFDSM5TcRuNr24e2sLs3pVsLCj5F2QEW'
        'FocRlsNbAFbcRu51PHwibK/SG/d5v5KKjVTvsvoHVptW2l1MlsraHXTOGUxyRxoJI23gszag7mQ5'
        'RZhob8CCBmK0/Ze0cDtEkw4jLigTIrBWV4xouWzAB0sEDLqCddDYjO7O2mzP1GIURzgXsD2JVG94'
        'id43XU6rfXQgmVINPS32NQmmjJ0qBtja+HwkfW4iQIu4cWY8lUak+Vc0258J+IclcJGsS8HcB5D4'
        '5e6vl2qtLDzq/wBUSpWhT1OtUr53xm3sbMbyYrEN4dawX7qkAe6oa4mQG4kkB5h2B9969a/858Ze'
        'h5njVyPpSlfP+z+lO0IDePFzeTv1i+Vnvb2Vu/R/4UASEx0YXh1sYJX9aPUjzBPkK5VMDUjmszpD'
        'Fwlk8jpNQNrzpEqTSMFSOQFidwDK0Y/FxXs+1oFhE+cMjWEeTtmQnurGB3mPIePKtT23tvDRyD4x'
        'dhJbNFh416wYe/ckcjRp+IO5fo8Wbz06bk9DtOaSM7gBjJ5nlkbq8K8ZWOFkAlvp8q2l1uM3ZJOh'
        'FwDcVljJkKIFNiCLgGwsBy/5oa01vhBwF43lOJRlzAqIiELWs4132Pu41e/8TNm85v2R/OtyoVW/'
        '6+hmNamlZy9TciL1ajLNmzqAL6cdAdDe/keFq05/hG2ZnzEz3FxYw7ue/UHy9tXJvhH2dYgnErvW'
        '/UkEG3jxrO71fKzXj0/MjbZYySBpksQwsLHTSrOUCdAoACxOLD6N2jCC36je6tVw/wAImzURVBxF'
        'h2VvETut2b8SAR47qq2T0+2fJMc0jq0jBVLRkKFGiKWG65Ja53Z7cKu71VnssjrU27KSN0pSlcDq'
        'KUpQClKUApSlAKUpQClKUApSlAan8IXRmXHxR9Syh42YhWJCsGAB14EWFvbWgH4N9p+pF+2H5V2u'
        'leqli6lOOyjhUw0JvaZx5NgbUDMpjwqO5IOaVlZm07S3bKToCMtwutgLkVOfoztgjXD4QnM7G8ps'
        'cwAAtfSwFgd9tNBe/UXQMLEAg7wRcH2VAw2Cwzgn0eEAMyj5NdcpKk2tzBrW9yedl8/0zu6XFnM3'
        '2LtVWsUwzsGViiyl3aydWqlbmy2AOtgCAasY7oDtOWQydVEtwuhxAYiyhdWI1OlyeZrsMUSoMqKq'
        'jkAAPcKrosbNaJB4WL1bOa9BuguKw2LXE4gooQNlVXzFiylddLBQGJ87VtHTnaOGw+FLzglr/IhW'
        'yydbbssj71trduVxrex2Em2tcE6Z7eOOxTSA/JrdIRwyA97zY6+4cK3RUsTV2pcDNRxoU7R4mP2t'
        'tWfFydbiJC72sNwAHJVGijyqrYeBXEYiOFmKqxNyLXsqsxtfS/Zt7agVmOiH9eh/xP8AKkr6k/pg'
        '7cEfOj9UlfmUh9meptD9rB/JVS/FpvaPaJsLm0kGg5nsbtR76xGHjZsqqCWNgAN5J0ArZ0w8eDw7'
        'DEDP1j2ISxByjRSzWtYlu0AbE6ai4zO0eL6moXlmY0vswa5NoftYP5Kj7bwIw+JlgDFgjlQSLEjQ'
        'i9uNjULEuGzMFCg5iANy3voPAVmOmH9fxH95/pWqlaSX2f6I84v/AD9lfRPpC2BnWTLnQXDKd6hr'
        'ZmjJ7raDztY8CN06R9D32hOu0MDNCyyhHIcsouoCgghTwUAg2IIPs5hW/wDwT7fMcxwTnsSXaO/0'
        'ZALso8GAJ818a44iDj/LDVa/dHWjJS/jnp+yeOim173PxcdSdWm3khmPd3llzHxJqKnR7aCgpMMC'
        'nZkUM0kqZi9hmMmQq97Xy3BPEXrqlK+bvcuSPfu8ebOZP0N2m6SK/oJzrlBWaUZRkKbshutje3PW'
        'rTdHtoKzK5wDNkKhUlnMmp0JARmI8NB5V0dtmYc6mCE/4SflXuFIV3iCqoUKyhVsMrXHvurey1Xe'
        'pE3dcznWC6I7XREAGBGULbNJMWXKEt3QVB7Ck243PGrR+DnGzvGMQ+FSNVCExtIzlQSfprqxudSa'
        '6pSpvlTVWG7Q43PK9pSvKegUpSgFKUoBSlKAUrylAe0ryvaAUpSgFKUoC3PKEVnO5QWPkBereAiK'
        'RIp3hVB8TbU++9UbVF4JBzRl94t/3qXV4E4ilKVCmufCFtAwbOmZTZnAiXn2zla3iFzH2VwmuvfC'
        '4rvhoIo1ZmbEaKqlmNopNABqd/4VzH4ixv6Hi/3aX+WvsYG0aV+bPmYu7qf8IFZTovMkeMid2VVB'
        'YFmNlGaN1FzwFyNatfEWN/Q8X+7S/wAtPiLG/oeL/dpf5a9cnFpq55kmmnYvpsFxb+l7P0/99F+d'
        'T8R0exbsmHafB54wVWP0tM4NrtdSb3so8go0AFRtm7OxERJk2VNNqCM8OJUC28WSwYHxvurLDFYk'
        'Yj0r4ll63OXzZcae0d/Zva2trWtauUpyvl+u50jGNs/32ME3R9iD/Stn7v06L86p6UYhJMZO8bBl'
        'Mhsw3GwAuDxGm+pG0dmYiQgxbKnh33CQ4lg17W0e9ra7rb6h/EWN/Q8X+7S/y1uLV7t/gw1wSIFX'
        'cLiWikSVO8jK6+akEfwqV8RY39Dxf7tL/LQ7Exo1OExVv/jS/wAtb2o8zNmfQmFnWSNZF3OqsPIi'
        '4/jV2sJ0JkzbOwpP1KD3DKP4Vm6/OzWzJo+3F3SYqJPpNG3Bg6eZ0dfwR/fUuomNHaiPKT+KOv8A'
        'qqIrJdKUqFFKUoBSlKAUpSgFKUoDyvaUoBSlKAUpVjF4jIBYZmY5UW9rtqdTwAAJJ5A791ECrEYh'
        'Ixdza+gFiSx5Ko1Y+Aqz6RM3cht/eSBL+IChj77GqsLhcpzsc0hHae1v1VH0V8Pabm5MmrkiZkJn'
        'nIs0MRHECYsT7GQD8auQ41WIRgyOdyuLE8TlIuraeqTapNQds4zDQx3xToiMwUFzYZt62PA6Xvwt'
        'fhVWeVg8sydStfw+3GzdXFDPMCbRyFeqU6EkM8uXNYDvIGuPImpPUY6XvzRQD1YV6xx/iyjL/wDn'
        'VdNrXIm3fQidL+y2Dm4JjIg3gsivFf3utbFWubZ6KxTYeRQZHmKkxySSs7JINUZcxsmoHdA41k9g'
        '7SGKw0c4Fiy9peKuNHU+IYEeytSs4K3DL56mY3Unfj87GQpWvSYjE+kzLaUoO6Mj5bZICCGCjiZd'
        'zE6m400uPj8USfkibFjYRSrlIEtlJvaS+VdRpr4ip4bNbaM7SsDPPjL3y3MZcgKkiiUiBXQXzaDM'
        'zLrcErzFVen4whsqKQqyFSYJV6wgJksha69pmFjcnJcWvTw2NozlKwbY/FqrZkBN2ClcPIQMsjIC'
        'wDEkMoDabr8RVpcfi7M5jYnMGVOqkGVThS9iQe38pdbHjpvK2eGxto2Gsf0gxIiwk8h+jDI3uQ2p'
        's/FStI6uOyFUqwidAbjW+c9699BewtrfQYrpq3XLDgF72JlUPbeIYyHmb3AL+tSEPrSZJy+ltE/o'
        'nhjFgMNGRYiCO45EqCR7zWWrE/EEaf1eSbD8hG/yY8BC4aMexQaZsfFvEGIXwvBJbyOZWPtQUklJ'
        'tphfSrWMtUJsYr6Ro0tjvAGQHnnYgHl2bkVh5tvwPc4oSwRDeJIyFkO4gypdGW+mUMc3iCL7Dh5U'
        'dFeMgoyhlI3FSLgjwtUcXHVFUk9Cx1mJ+qh/bt/tV4caV+djdR6w7ae9dQPEgCrr4yNXEZYBjbTz'
        '3AncCbGwO+1X6zdcjVmilHDAEEEEXBBuCOBBqqoM0RiJkjBy3vIgG/iWQcH42He142NTEcMAwIII'
        'uCDcEHcQaNEKqUpUKKUpQClKUB5XtK8oD2lK8oD2ocIzzO5+gBGvmQruR53QfqGplRdn7m59ZJf7'
        '5t+Fqq0IXcU5WN2G8KxHmATWHwUJJEYx8vWFBKyf0csA30spjJC305VlNok9UwFu1ZNeGYhb242v'
        'Wq4Nnl/peVI2hjXcGJkQF7ZmNrDLm4EdsnWykEaVuJmBgjCUjGMxV3YhRaBjot2N3j3ACqsBg1kE'
        'sE9p1imXJ1qIxHyUbg7rEgu2u/Wtc2Pjnx4kxk8CK0KdmORTIq95mKXy5WbKAWIY2tw0Of6NYp5G'
        'lZ1VWYxuQM2jGNVIuwBtZBwHGroR7NlYyuPhLxnL3h2k+2uq+y+h8CRV2CUOquu5gGHkRcVXUXZX'
        'zEf2Ft5WFvwqcCcSVWtSN8X4oudMLiXBY8IMQdLnkkmmvBvtVstWsVh0lRo5FDIwKspFwQd4IrUJ'
        'W10JJX0LtK1qOabZ3Yl6ybCDuygF5cOPVlUavGODi5A3jjWwYXExyoJInV0YXDKwZSPAikoWz4BS'
        'uXaUpWDQpSoO1trwYVQ0z2JNkUAtJIeCog1Y+VVJt2RG0s2X8bi44Y2llYKiAszHcAKwnRrDSTSP'
        'tGdSryqEhjbfDADdQeTue03sHCqYNnz42RZ8anVxIc0OGuCbjuyTkaFuIQaLxua2SujagrLV69jC'
        '+p34Cou0XIjspILFUBG8ZiAWHiAS3sqVUTG9+Hl1pv8AspAPxIrmtTbLk2FiMRidEMeXKUKgrlA3'
        'ZeVYGQRmZerCBM8Kxy5XURBct4UITKA1su8C7lTqADsM/cb7J/hWu4aOVsOnVDNZ5FkQhWVo3DGx'
        'RmUHUxneDYngSCTK1lcv5ZZvlUEYjdo5MjTWLMMhjJPVnISBHdddw3XN482IV5BMALHqZTJZy+HT'
        'KrNEcqkAMASe0NJCSLAXrgwSjDyEsUsyZkEbAK0YFlKCQkkjJ3WsQEt40NhpVw84ZOrRcO6xoFVA'
        'WYPmJVZHzHujU8TzqmpzTWhskUgYXU3FyPaCQfxBqNgRlLxcFbMv2H1HsDZwByUV7sz5v9eT/Mak'
        'X9Yk/uov+qai4mZKzJdKUrIFKUoBSlKA8r2lKA8r2vKUB7UOE5JnU/TAkXzACOPZZD+seVTK450o'
        '6e4x8QywMIo4pGCWRWYlbrmJYHfroOBtrXehRlVbUTlVqxpq7OtY9GMZygkgqbC1zZgTa5AvpWO2'
        'Tg0woYRYacZjc3MPieD+J1Ouu+uY7O6YbUlD5scy5QNeow5Ave7NdRZRbU+NSn2/tcFh8ZQ6X/8A'
        'Si1sATYdVcixBuOFzwrs8FNZXXr2OSxUXnZ+nc6fPMXRkbDz2ZSp1iGhFj9Oo2wdniC6pE6IEQDM'
        'UuSC97BDYADKOH8a578e7WuSNox5QxF+qh3akEnq7bha+7MCOFWJekm1wjSDaCMFVWIEMROptb5v'
        'ThU3OXmXr2LvK5P07nWcfMVjOXvnsp9ptF05DefAGrsEQRVRdygKPICwrhq9Otp51dsQGK3sGhiy'
        '679Ao4aX32J11Ndf6K7Z9NwkeIy5S1wy8AysVa3hcXHgaxWw06UU2apV41HZGWpSleY7isNiejkJ'
        'cywNJhpCbs0LBQx5vEQUc+JW/jWZqmSRVBZiAALkk2AHMk1qMmtCNJ6mFEO1I9Fmwcw4Z4pIW9rI'
        'WHuUVYj2jtNpXhGHwQZFRmJxUpWz5rW+Rue4eXCsv6YzfNRMw4Mx6tD7wW9uWx51jMJJP6biLRxX'
        '6nDXHXNbvT216vwPCuqd07pHNq1rNlRwG0ZfncZFCvEYeDt/tJSw9y1K2ZsHD4djIqlpTo0sjGSV'
        'vDO1yB4Cw8KvnHZPnUZB62jR/eHdHiwWpYNYc5WsaUUe0pSuZsVHx8RaMhe8CGUXtdlIZQTwBIt5'
        'GpFab8I3SqXAJGkAHWSZjmIuEVbXsOLEsLX00NdKUJTmox1MVJqEW2bdBMrqHXcRcaWPtHA+FY19'
        'gQlr3YDdlCx6DgA5UuoHCzdnhaubYfa+1w7KuMKrmcsThogCwALMgyWKEkWNxmuzW0aq32ztwLm9'
        'MHA26iLunQHSLvX+jvPC50r0bnLzL17HFYrL+r9O50GPCTnR07zQPIwK6vHfOQL7j1MX3/A2qh2I'
        'GCvKzCQ9p7CM2cnMcshUuLE2BDCwAtaudLtzbl2BxqDL3j1UZsdQBpFqd2g9YeNqZdvbbGY+mqQo'
        'cn5KK9kFzcCI2015cL7qu5y8y9ewWKSz2X6dzrsUaooVQAqgADgABoKjbO7QaX6xsy/YACp7CBm/'
        'Xrk77Z21JGA2LTK6o2UxxAsrm1iBF4ajiDYXvatn6EdK8TLipMDimWRlDFJAgQkoQGDKNONxoNxr'
        'M8LKMW7pljiFKSTTRvtKUryHoFKUoBSlKAUpSgFKUoBXzz0gwLYfGSRzhl+VY+LIXJDJfQ3G7x0P'
        'GvoaqJIlbvKp8wD/ABr04fEeC3le5wr0fFSzOBH4uY2zsPmwttAT2Q5LMNB3tTbffwqiVdnAkB5T'
        'bOLhhZtTlscvK3ncnlXfPRIvq4/uD8qeiRfVx/cH5V6N+XJ9fY47o+a6e58/4l8DkYRs17HLcmzM'
        'HYKW09Qiw577a1cEuAtbPMoOXMofTd2r3Bvbhv7V9wsa756JF9XH9wflT0OL6uP7g/Km/Lk+vsN0'
        'fNdPc+d9oPhyw6gnW9xyOY5QP1bafia7P0EwE+H2bGjIBISz5GuDZnLAH1Wykb9xOtbGuGjBuEQH'
        'mFANXa5V8V4kVFI6UcPsScrlnDYlZAbXBGjKdGU8iP8AvuO8Eir1WMThVchrlWG510YeHIjwNxoN'
        'KtekSR/OpmHrxqT96PVh7M3PSvLa+h6L8yVLIFUsxAABJJ3ADUmokEJkIllHjGh3JyZhxk/6dw4l'
        'mJcSNEgIKteQ8mVMthf7TIfIGptNENSiWRVBZmCgakkgADxJrXcDix8YTSnE4MwyRxJGFmBkLIWO'
        'ovbfI+7+zyNZNYxNO5axEJVEBFwJCodntxOV0AO8drnVSF3bK2VkYPcFb2swUgg6EG/hu40Ttf7j'
        'Z2s+RkKgSL6P21+a+mvCP+2nJfWXdbUWIObzAKYpGgBJTKHjub5QSQyfZBAI8HtuUVkCKidgKVCw'
        'L5EZLE9UxQAbytgyAX3nKyi54g06qWXvkxr6qt2z9px3fJeXe4VbC57NiWYmOGxYaM51SPwPrN/Z'
        'HttcX0H4YdnylYJwCyIHR2t3S2UqWtuBynXde3OujxRqoCqAANAALAeQqsiulKr4c1JLQxUp7cXF'
        'nzjgkwpW8spU3Og5dmx0U33vxHdA+lcX2j2fqRNIbB9NNSD2NcmmYD2XHLX6A9Ei+rj+4Pyp6JF9'
        'XH9wflXsePXJ9fY8u5vmunucBWHAAi+IYjMPokALluSwy3vmBWwO4g1cwgwK3viX1OWwLgFLal7J'
        'xt3R61r6XrvXocX1cf3B+VPQ4vq4/uD8qm/Lk+vsXdHzXT3Pn58NhDE7pOcyqvZYgXYtYgDL2hbX'
        'wtvPDZ/glwMj4wzhT1aRuC30czWAUHibXPhbxFda9Di+rj+4Pyq8igCwAA5AWFZqY3ag4pa/csMJ'
        'syUr6HtKUrwHsFKUoBSlKAUpSgFKUoBSlKAUpSgFKUoBSlKAUpSgIp+f1+rNvvDN/pqVUPG9l45e'
        'AJRvBXtr95U8heplVkRjdjtczswIfriHXgtlTq7W0N4+rN+beFhKhwUSSPKqKHky9YwGr5RZcx42'
        'FQtoZoDJiBJEilVzZ0ZrMtxcBWGYkEC2/sjU6AVYbbWHaNTJPh1YqCyiZCAxHaF78DQqdivZzda7'
        '4j6LAJH4opYlx9pmNuYVTxrIViej+NjKejq6M0QC3VgwdBojgjiQBccDfhYnKsQBcmwG+gI2G+dl'
        '809+UX/DLUqomzQSpkIsZGL23aWCpccDkVbjnepdJakQpSlQopSlAKUpQClKUApSlAKUpQClKUAp'
        'SlAKUpQClKUApSlAKUpQClKUApSlAcm+FbauLTFCHrZI4TGCoViiyXuHLEd7lY7tOdYFNqKwUfGO'
        'NRsqZ74iQqWKZnt2uDaf8ue5ywo4s6qw8QD/ABq16BB9TF+zX8q90MXGMFHZ0+cjyTw0nJy2vnU4'
        'tJtBbG208UDlVh/SJTrY5l1YcdeeluNWZNpHNZdqYvLZtTPJvCBgdG3XOW1ieyeddk+I4V+bVUHq'
        '9WjJ91gco8FIFe/FZ5YX2YXX/rt+FbWMhy+dDLw0ufzqcebaIt/5piiQ3183aUheIbgST+HCrONx'
        'T9S7ptHEuM2TK079oaDUFtbi58ANa7Quw4LguiyEG4zIgUHh2VUA+BIJHOpPoEH1MX7Nfyqb5FcP'
        'x2G6t8fz3NK+CbaWLnimEzySRqydW7sWOY5s65zqQOwfC9b9VMaBRZQABuAFgPZVVeOrNTm5JWPV'
        'Tg4RUW7ilKVzNilKUApSlAKUpQClKUApSlAKUpQClKUApSlAKUpQClKUApSlAKUpQClKUApSlAKU'
        'pQClKUApSlAKUpQClKUApSlAKUpQClKUApSlAKUpQH//2Q=='
    ),
    'display_image16.jpg': (
        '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'
    ),
    'display_image17.png': (
        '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'
    ),
    'display_image18.jpg': (
        '/9j/4AAQSkZJRgABAQAAAQABAAD/2wCEAAkGBxMQEBUQEBAVEBAPEBAPEBAVFRUWFRAQFRUWFhYR'
        'FRUYHSggGBomGxUVITEhJSkrLi4vFx8zODMsNygtLisBCgoKDg0OGhAQGy0lHyUtLS0tLS8tKy0t'
        'LS0tLS0tLy0tLS0tLS0tLS0tLS0tLS0tLS0tLS0tLS0tLS0tLS0tLf/AABEIAKcBLgMBEQACEQED'
        'EQH/xAAbAAACAwEBAQAAAAAAAAAAAAABAgADBAUGB//EAEIQAAIBAgMFBQUFBQcEAwAAAAECAAMR'
        'BBIhEzFBUWEFMnGBkRQiQlKhBmKxwdEjM4Lh8ENTVGOS0uIkcrLCFnOi/8QAGwEAAwEBAQEBAAAA'
        'AAAAAAAAAAECAwQFBgf/xAA5EQACAgECBAMGBQMEAgMBAAAAAQIRAxIhBDFBURNhkRQiMnGBoUKx'
        'wdHwBVLhI1Ni8RUzQ4KiJP/aAAwDAQACEQMRAD8A8Wpnkn6AWKYEsaOibIRAEzLVjNosUGBVkvAV'
        'kvALFMBpgjHZIDsF4UFkgFgvALHpC5gDY9cGDEmVZTEVY9IRibBUGsQISAyyidYxM6FMxGDGJgSC'
        'ABAvujoGwmmeUKJtCnTfChi3iAl4AG8BEvAAXgAM0QyrEVLCBcFbMF4HRYLwAN4gsF4BZsUxnPZY'
        'sZLZYogZtjGAkzFXMDogIDAqw3joVgvALJGMWA7JHQWCAWSILIYDNOFEaJky8iBNlZtEMkBlNeJj'
        'TM94irHRo0OzVTqx0Q0PtoEaS6kb6ndwjSJaLWxAHSMjSys4tecQ9DAcQDHQaWUPVHCKhpFe3ior'
        'ST2iKg0k9ohQaSe0RD0g9ogGkz16t4FLYqvAdkiHZLwFYLwCzQtWMhotWrAiixa4gZuJGrxjUTJU'
        'qXhRstiKYUDYbx0KyXjodkvCh2C8YWGAAgMl4gATAZrwkaIkXtAkyspzSS7VFkBWU4iJjizNeIuy'
        'XjCw54WKx6RubSkxN0aa1bKPwlNma3MbVSd8my7FzwFZNoYCssz3jFZUzWiHYM0QWTNCgsmaA7Jm'
        'iYWC8QrJeA7JeAWS8Asl4BYM0CdQc8aDUEOYx2HNAVkBjCxgY6CxrwES8YyXgAYDJeAyQAkBhCxU'
        'OzZhaZAuQQOfCCRlJqy4wFZWREOxTEBRid0TLiZLxFEvALBeArL8JvPhHEmbJjDqB0jbJiZ7wsdg'
        'vAQLxisemYITYrmArFvAdkvEFhzQHYC0QnIl4gsl4DsN4BZLwCyXgFi3jIsl4DsN4x2G8YWG8YWN'
        'eMLCDHQWNeFDsN4BZLwHYYhkgNAvEOyBrborGdjsntvZaVFDrx4G34GNSo5M/D6/hdM7XsmHxSls'
        'M4SoBc0zp6rw8RpK2lyOHx83DvTlVruedxuakxSopVh6EcweIkPY9DHkjkjqizOcUIityjEVwYDT'
        'oz5pI9QM0dC1EUwoNZvpU8vG5tLUaM3ksFWmGNzfdaDQLJRUaA5mLSPxBTSHWFC1iFB1joWsAFoU'
        'LUBheFBqKc0QaiZoBqJmioeoraprKowlluQweKi1kDnhRXiBDxUUphzRUVqDeAWLeMiyXgOw3jQ7'
        'DeMLCDGFjAwQWEGMdjgxjDAdhvEOyXiKJeAwSWMBMTGC8kLOjRwwYCphXbaIMzUzpUBG9kI7w6b5'
        'SXVHFPK17uVKn16fXsdfBdq08Yns+KAFTclTddunJum4/SWnq2Zw5MMuHl4mLl2/nQ8/2x2Y+GfK'
        '2qnVH4MPyPSS40dmHiI5Y2jAWgauQM0KFqBmjJ1BptqPEQE5HVMsz1CkwDUITCg1CMYULUVMY6Fq'
        'EJhQtYt4qDWZi0VBqYM0KFrIzwoHN0VLKZjGxs0VFag5oqK1hDwopTGDxUWpjB4qKUw3ioqw3gOy'
        'XjCw3jHZAYILGDRjscGMdjAwHYQYFJj01LEKoJYmwA3k8ohuSSt8jdheyqjlBou0aoikn4kFypA3'
        'HSFGE+LxwUutU/ox07JJUNnFmw9TEbjuQ2KeMVMHxaUnGvxKPr1Fr9kOoJuCFpU6zbxYVNy9TE4s'
        'qHFwk0q5tr06mPE4Z6ZKupBUgNxsSLgEjpIaaN4ZoTScWZmMAlICVSpDKSCDcEaEHmDGZSpqmdQ2'
        'xYuAFxSi5A0GIA3kDhUH1l8/mcl+C6/D+X+Drdj41cbSOFxH7wC9N+Jtxv8AMPqJSd7M5csHhl4k'
        'OR5fHYRqNRqbj3lNuhHAjpIqjuxz1x1IoynkYF6Zdg7FuRgHhz7FlLDNcacRGg8KR2PZml0zNY2T'
        '2U8/GOh+H5ljYQBSbi4SoR4jdHRLjv6FC0E2jXIsKtADXTKb5vKSTKL0p+UvVci/2WnkvYX2THf8'
        'W1sPPLLpEU9VV1Xpp/csTC0swuFtnwwOvwlCX+selENyp12l+e32MVamoCWA1p3b/uzuNfICDSOi'
        'L3lff9Ec5iLnxkbG1iOoMVCaT5lFShyMRjPBa90zmmwlWmcrx5IkNS28Q09geSviRAwPGFMSlF8m'
        'SA7ZA0KBTGDyaLUywNJo2UhrwKsl4Dsl4BYbxjsYGMdjAwKLBApM24Ls96pA7gfMEYg5WcDuX5xq'
        'LZll4iONN865+S7nSd1pKVRCC4RwvxUMRTNjcnep1jeyOeMZ5ZKUnsrV9JRf6ooq42uzFlGzvVNY'
        'BfhcixIJ/rWS7OiHD4oxp77afoULTrEWzmwVha57pOq+BJ3RaWb1iT5dV06mo066k5mzC4zXswOx'
        'ItfjlBIhpfcyXgSqlXbp8X6s1Uccp0xCkrtXxFQD+1qW9xCDuUecpLuZT4WSV4n0UV5Lq/NlOM7D'
        'XKXRg2RNpXIIFNWc3WlTPE2O6HhoeLik5aZqrdR520ubfZHM9mXlJ0o7qQyKFIZdGBBBG8EbjCkN'
        'xi1TR0cWQQuLpAI4cCsB8FbeHHRvxvKaXM48S0t8PPdVt5rt81+R1u2lXF4VcWgG0pi1QDl8Q8jr'
        '4GN01Zw8HKXC8S+Hk9ny/T1/M8uHk2e4TadIWINJ9R4j8YJifI6zGaHOJeBLBtDz/CBLimYjWba2'
        'vp4Dl4c5PUbhHTyOx2b2qtO4q0lqqdQbLmU+JGomsZVzRwcTwryU8cnF/WjY3b+H/wAIPRP0l+JH'
        'scfsHEf7v5/uIe38P/hB6J+kfiR7C9g4j/d/P9znv9ocNc/9IN/JP0mbyR7FewcT/u/n+5U/b2H/'
        'AMKB5J+klzXYuPBcQv8A5PzOfiu0KT92ll/0yG0d2LFkhzlZzalRfCSdLmlzZnKq27U9Ibo55+FP'
        'kVNSAOhPiB/OXqOSWGntZBcfE3oP1haFpyLqyxLni28Lw3m9uPSLYtSkuaANdxO6+vLdziexpD3u'
        'TY4pRG6x11HFLrFRWkcUesdC2HWgvOOibLFpJHQtTNbUaaIpIGapdh0QaD1N/SOtjOOScptLktvq'
        'KroOH0gbVI14PK7WPuLuLkHKDwBI3XjSM8spQja3fbr9Ddj8fs70lTKTbaILMgYWIemeFxHLbYw4'
        'bB4jWSTvs+TrqpfI5vtnT6yD0VjQDijAtQRZTp1XF1puw5qhI9QIUKWTFB1KST82io1XU2uQRa4P'
        'iDYg9QIjTTGSv+di0Vw+lQ2Opz+JLMxHxMdAOECdLhvD0+yXklzZMPj2w7hai5kVs4ViSi1SBZyB'
        'vI0uIrp7mWaEMqbVpva1za7eV9zR2tSVhtqbNUF/2tZrKtVyf7Nd5AhJdTPhM/LG6X9qW9Lzfc5F'
        '+kk9E39j1hnNN/3dcbJuhPdfxDWjXM5uKi3DXHnHdfqvqjq/ZOuadaphagFqmZSp3Z1uCPMX9BKx'
        't3TOD+pwU8Uc8OlP6P8AZnA7RwbUKz083cYgX+XeD6ESGqdHfgyPLjWSL5mV8Qw+AnqIypZJx/C3'
        '8qLaFS5FjxEFZepSWx2TNDGwXgIUmOxCkwJsraMkQwJsUxiOU+88rnWQaX0Hw5tmPJCRcA63HOIi'
        'fReZpWtS0uzbqeayJvuc9tNwFrQ2Mqy70l16v6f5Kqi0WGpY7vhXfm1//P1iugeOUucV/F+4FFJV'
        'IVm3PbRRc5vdBPLLvibsrHCUKVLp+W/3M0mjqAViE4jI9uHxK3pf9Y7M3Aqt04W+t4WJRSd0ODKK'
        'skBNjARk6htnGTqFQNcLa+YgDxOkYnPSrfI39p1wazBe7TtSUfdQZfxB9ZT5mPBqsSb5vd/XcoDx'
        'UdR3sOWw9DORUps631UPRrA91T8psZolSPMm48Rm0pppebUo9/mjjq8zo9gR1B1vYyWkUmdf7NYN'
        'XL1a1mo0FzEczv15gW3eEqC6s4OP4icEseN+9LkX1vtrVL2pU1poNFDLfTqb29IPK+hz4v6Vh5ZL'
        'b78kdAVV7RovdFTE0lzAj4h48ja1uEfxrzJ0y/p2Vbt45HkrnpMdz6A00Qai7Mm5AOSwJPMqqrxJ'
        '3k8BDdmE/cetfXl92+i6LubOyWVgUfZhkBC1azG1JDoQicWvKRzcXBpqUb+UVu33b6I4tdGpsQrb'
        'RQTlJBXMvA685OxvF5lFPn5PmvKyr203sUK9TuHnHW12JcU9WmUGvN8jvY3FFa9HFC37RKVY2+Ye'
        '649VPrBt2mZYIa8M8Ha19HuvzN/21wwFZKha20p20W9yvHeOBErKt7Ob+kZZPFKCXJ/n/wBHnsif'
        '3jf6B/umdeZ6tz7ff/AFw9PMDna9xrl/5RpUZThe9b/P/B1Gw7H93UuR8JXUjpY6zVUckvFX4qXn'
        'v+wASNHpuDz1A/CJRH46Tpuvv+o2nBW9f5QNLb6/z1EJHI+v8oxOyBb/AAMfP/jGiHKuq/n1Iaf+'
        'W/8AX8MZGv8A5L+fUU0/8t/6/hjoWv8A5L+fU5NdHJts2ABNhlPr1MzZcZwXVepTSqZTqLgizDp+'
        'RiLkrWxKtO2oN1O4/kesQ4SvZ8xIjQkBkiYWS8QWS8B2SAtjOHZd4zDmN/pNKT5HH4mSHxK13Q6V'
        'gdxhVFRzQnyZZmgXYwqRkmvsmqNvTuRYOGP8Ov5So8zm4t/6M0ubVepjq1FYkneSSfE6xbM3WlKu'
        'waKsxAVgLkC7aAXPE8B1gkEpSUW0+XkdbtiqqhUyClcljkrF6bW5L8O+VP8Am5zcHO25SlfzjT9e'
        'pzxb+jM6PTTJcDfaKirPcdj9lf8ARtT2gBxIV7gdwEDTfr9J0Rh7tdz53iuN/wD64zUfgtfPmZG+'
        'yAIscRcf/Uf90l4vM6f/ADN88f8A+v8ABt7A+zhwtU1FrlwUKZClhqQb3ueUccbTOPiuOjmjpcaV'
        '97/Q8f25hqmGrmmxBWwbOBwbpeYyjTo9nhuMyZYKde736mfD1LkEPcX1HTiDbW0imdqkpq4yv0/Y'
        '6OHBp4kEFkudDsrlQw3ikfpGtmZTqeF3v5avzZPtAl6oYmqxZRdqqZCxGnujla0JcxcFpcKqOz5R'
        'dnNIFrcOUk7NqroX41B7NRKvkKPXTfpqVYaeZlXaV7nn+Go5ZaZadlXbrZ1ftJiaj4PDOCr2ChiN'
        '+qa/+M0lTSs4uHU8WWXhfN/Lujz1HEK3xWPI6GZ6WuZ6uPiMc+T37cjQosQd9iDvio2Z0hiU5/jL'
        '2MXFkOKT5vxj2J0+RnrNSO9reBIjUqMMnDwlzVfWikYsJorBxy1zD9Y7TMlrhtHdfcYdp0+L5ehu'
        'ID8eH4tvmEY9Due/hcwexUZRl8O4Gxi8z9YWOr6GNa+b3WNt+Vtfd6Hp+EixSjpepL5r+dSVdb5t'
        'HS2b7wuBfx1Hj+IEXpark/t/Pt+QY+4vi/8A6xFxfvv6fqJA1RIigRMLFMQgQES8AsTzlmO/cV6Y'
        'P6xptGc8UZc0VmmRqCW6SrTMXjnHdO/IanUU6EWPWFDjlg3T2Zv7MdRWXcB73L5TKjzJ4injaXP/'
        'ACZlqjnEb+JHuX4XEAOp0tnXvAld47w4iNcyckrg0r5Plz+jN3bVVGK2FNhY32VMoOG++8xz37fQ'
        'x4S1FqSl/wDZp/8ARz6+EF9LqLAi17H/AFAGQbxxqS5tFe0y95PMCTRp4mj4o/U+qdkVV9npEEfu'
        'qf8A4idkfhR8rxFvNN11f5mHt/tGtSeiKJUipUyG4vdjay9Ba+szyOSa0nXwWHBOM3mu0tjtit4+'
        'hmhw6DwP21rH2o+4T+zTl1nLl+I+l/pc3Hh6Svd/I85scx7uQ8wdfQSNVHW8OuV6dPmmb2oVBiEC'
        'k6FPcQGk514Fjoet5S03VHNJZ/DcnNNb7czT9oHUOgcV6bZSbV6me4v8JB3b45p3sRwOTGk1Nr6W'
        'vXc5wpryBmVs9VY8b6GhnUUVXQftHbh8qj8odCVGMZ3slRtx/aCnC0qeYe6V4/dP6ynvFI54Rjjy'
        'yyN7M4tTI2/XwBv9IK0aZPAyc9ytaTbkdgOolX3Rh4U+WKbS80EV8ulQN/3XNj1i03yH4/h7ZU/n'
        '0L0ZG3WMKN4zxz3i7Cco5D0hQ24oU1V5j1joh5Yrqit6infr5Xjozlkg1T3KWUb0zKeg0j+ZhKKu'
        '4WvktibRx3lv1EKQeJlj8Ub+QgxQJtYjx0icNiY8WpOqf12N1XMTU0HcXj95InW44udR5c/3LRRJ'
        'RfF//WKjeL95/QIw8KNUyt6dpIykmAwRAAwEC8BWVZT830Eu12ObTL+77ImXqfWOw0d2ybMdfUx2'
        'J44/xjFAd4gNxT5hpJs6qspFwynW1rSkzlyYo02ha1TI7I4ylWK+hjcdxw4lUtSGTEgEEHUEEcdR'
        'FTNfFhJVZ3e2K5q0hUBrVQh1c0hTpKG4Lpcm9ppPdX/0cHB5I48jhpSvpbcnXeznVq5ZQ4Vjb3WP'
        'vG3LMW0HQCZs9CE9LcUue/Rfz5mc1mPwjzMg3U5/2/c+m9j0QaFLMAP2VO1j90TtjH3UfJcTnlHL'
        'JJ9X+ZpdSLZlDhTmW41U8xyMbQozjK0nV7PzLPal43HSK0HhTs8D9s649q0DH9mm4eM5MyuXM+i/'
        'pmTRg0tO7fJHIwhZnAFNjxOinQfdJF/CZKK7ndPiWl8L9UjXgGL175aKqLkCqzLTbgBpcjnKiouW'
        '7Ms2TNHFUYv6NX+RX22l6pXZogUAFVdqgvvurHxGkcmk9icGOeXGnOnfdU/0Oa2CHBiByiWTuipc'
        'Avwya8g7YKAHp7r6gaR1fJi8VYklkh9a2NhrqVABGngJLR1xy42uaE9pUfEPWGl9gfEYl+JeoPaV'
        '5k+AJj0sn2jH0f2YDWB+Fj/CfzhQnmT6N/T9zNUoBt1Nl63A+kpNrqcuTBGb2g152l+oNi1PugOO'
        'trx3fMnwZ4fhWpefMsTGLuIynwhpZUeLx8nsyw4hfmHrFRs82P8AuXqDbrzv4Ax0T40O4DW6N6GA'
        'eIuifoVVDmFihPp+sXLqRP31Tg/t+5qp4druVNhlX3Sb8UlWupzRxZI7xdeXqTEY11UDIDYtr6Qq'
        'L6lPLmi/hsrpYwtuceFv5yGqOjFlWTlJGyk9xYm8k6EmiiuljEUVQFYICsF4Csxlag0BuJtcGeY4'
        '8TDZOw03zfGQeWg/KDVdB48mvnN39C3ZdW9ZOo3eJdW/UgpDqfMx2xLFH+N/udLtPs9VSnUVRZha'
        '/W1x+fpKkqSo5cOSOTJKM1ugdqqGyVbaVqYJ6OvusPoD5wl3L4bZSxP8L+z3RzTRG9fdPOKzSWFc'
        '47M63ZmJLoadVc5RTZ3e1KjT3Zgo3tcmaRpqv4jiya8c9T270lbfzMi11RijEshuQ2RrlfnRTYXN'
        't53TPSzrfERkrXxdv0broVViVPdYi9r8L6XF9xIuLyXHzN1xF8k2drC/a/EU0VFpoQihQWBvYaC9'
        'mmqzNKrR52X+n48knPTLfzX7Mu/+a4r+7ojyb/dH7Q/5/wBk/wDiIvlfr/gi/a/EE++lE+Ctf1zS'
        'XnZvi/pMV8Un9H/g5HaOJq16u0uCzZVCAWHIAAzPUpPc61gyYFeOW3mI+NFNMrL7zAFtAQBrpqAV'
        'YEEdbw0bbE+2NSvIqrt/N0djA1zQolsrK1Rc2V0R6OIW2iXG5tecpR0Ln+xlPL7RkpRtLk06kn+R'
        'w3quSTswLkm17AeAEz0x7nesmaqUPV/4FvU5KPUwqI9XEP8AtXqyFXO9wPBf1h7vYThnfOa9P3BU'
        'wqta+8cRp9I1NrkTPg8c0tXP+dBAHp90Zl4c47UuZlpy4NoK4/ctp49Tv90w0M0hx0HtLYc4tPmv'
        '4Q0sr2rF/cT2kcAx/hMKD2iL5J+jBtz8jfQQoTzPpFldS7b6Y8yI1t1Im5T5w9WioYSwuPdbxuBH'
        'qMVwlLVHaXz2J7Q695bjmIUnyF4+bH/7FfmOMWh428YaWaLi8TXMPtCndc+AMnSy/aIPlb+jNa4j'
        'Q2VjccvD9IULxO0X6GZ6rH4Dx3kRUu5XiT6Q+6KHoFt6BeoOv4SlJLqYTwSyPeKXne/5DpSqL3Wu'
        'ORi1RfND8LiMfwSteYcRVYfvGK35AStKfJGby5IussmvlQtJQdQ5a3X8pDb5Ub44xbUlJv6/oW3k'
        'HRYLwCxbxmdldSiG37+YlqTRhkwQnz5lXvru94SvdkYVmxct0WJiAdNx6wcWjSHEwls9men7Ktic'
        'K9D401T8V+tx5zSHvRcTzOKb4fiY5uj5/r+5zcD+0RsOe/c1KQ/zALMnmPqJEd1pO7M1jnHMuXJ/'
        'Lo/ozBeSdljUauVg1gcpBswuDbgRygnW5M4qUXF9Tr16KYmmXLZXUbStXIsEOoWhTQHUXmyakr9f'
        '2PLlGWKailz2ilz85NnLd6lA7OumZQFuPiVSc9geF7i/GQ0uTN4zm1rg7W+69N+9egl0e2VtTYWO'
        'mtizW6C1usnwzVcXF7NMKYZzuQ65fiHxKXH0EWjzL9prlF/zb8x0oNxyKDl3tfvIWU6cNLdItC7l'
        'e0Zeke/XtsMKrd2moJcZdQSTmAuluJDDQiC09By8Z7yaVfodHs3AMCtatVUFiWpsygoKqk3p1r7i'
        'bS4xS35fzqc2XLKV4/iSq0lTp9YmHtSuKh/ZXo07htkDdBUtqyjgJLyJ9DaHByirUt+/kYPaGXvi'
        '45iLSnyNPaMuLbIrXcZcZm3KfUCDx1zKhxqntGL+w+d/lA8WiqPc18TM+UV6k9/7o9TCoivO/wC1'
        'erDkf5/RYbdg05nzn6IGwB7xzdTw9I9T6B4EX8bsrOGy60zY8eseq/iMZcM4b4XTIMYy6OvnHpT5'
        'E+1Tg6yxLPbE5/QxaWa+14u5PahwDHyMNIe0xfJP0YDXPBG+kK8xeNLpBg2j/J6kQpdw8TK+UPuV'
        'mgWPvKoHS947rkZeA5y9+KryCtJ1Pum4+WFp8xPFmxv/AE3a7GxMVbRhaGjsEeLp1NUNtk538jJ0'
        'M19rxdGNnHBWPlDSV7RfKL9CAnhTPmRDSu4/Gm+UH9gVg7C2RbdTeGy6kyeWSrSvqzmnC+Cnhlva'
        'V4hz+xt2+T8hGSoPiuIJw7ESx8SvxbfzyEV1PeLA+JlNPoZxyY38TlfzZqmR6NkgFhgIremDvHnK'
        'TaMsmKE+aLezcS+GqCohuBoy81O8f1ymkZqzhz8JKUNN2jp9s2zDEU9AxViR8L8G6X/GE1vqQcLN'
        'Rh4WT5fTsyvF09sproNR+/QfC394B8p+hiav3l9TbDPwpeFJ7fhfddvmvyOdeQdhZQrlGDLvUhhc'
        'XFxqLg74J07JnBTi4vqdfD9p03AFYXAapXq3udvVtZF07o18Jopp/F8/mcOThskW3ifaK/4rq/Mr'
        'r9k0yjMG1TDpUcizDau3uoOUejbZ8kLx3KWmUecml0dJcymr2FVpsVWoGC1qNHce9UAN7dLxyxme'
        'LipJJrqm68kxsPgVuodiM1StRNgBlqUxcXJ4GT4K6s3fHutl2/n7Fi4qkiAonvVKQNwQXo4mm2jX'
        'J0Bh7sf51EvGyu62t/JxfT5+Zix3aNWqWOVUV2DsgY5S4Fs9uZ3yJSTNsOHJjSpK1sm3vXbkZPf5'
        'qPIyfdOis76pfRjJSc73sBvIAhcewaMr5z+yDVphhbdbcYlKi8mGM40yoZ03e8JVxZz1nxcveRPb'
        'xxU38Y/DF/5BLZx3LVqMdQo/1fpFS7m6y5ZK4xXqH9p90epi90d532XqwZH+cDwWO12FozP8f2Js'
        'TxcnppYwvyDwJP4pt+gGwqnhYw1MUuFxveivNUT7wj91mN8Ri57odMYp3+7BwZpDjMcuewxxS87+'
        'AMWlle1Yu/5g9pHAMfIw0sPaY9E39Bqdc30pt9BFpXcPHk+UGaCzEfux5kRpJdSJPJPZwX1Yvs2l'
        'xZWvwJtHr38iFwvu2vdl8yoYuohswzDn/OFRfIXi58Xxq0a0xqnfpE4M1jxmNrfYD4teFz4AxaGV'
        '7Vj6W/ozA+JudEb0hp8yXxPaL9BNq3BPUiGmPcnxsr5Q+4rhm3ovnKVLqzKayz5wRbeQdRLwAl4w'
        'JeAEgI7XY+OQD2esAab6Bj8BPDwP0muOSWzPN47h5NeJi5rmu/8Akzdodn1sFUFSixame6d4IO9G'
        'G4/nNJe47OTBNcRDT17fqiirlqe/SGVt70eK8ynNenCZSj1R6GLiHH3cnr+5lBkHapJrYN4igqxG'
        '4kQFsy/2yp/eNqwc+8dXG5vHrHqfcjwcf9q7fTsVVKhbvEtdixub3Y728ZNstQh2RmNEjVT5S9Sf'
        'M5ngnF3jZBiSNGENF8gXFuG2RGrDqzqXykUwbFza1+Q5mJ46VsuHFqctMUSviCfdSnlQbgTqTzJ5'
        'wenuOMs3PT9ym7/dHqYqiXed9l6hyv8AMB4CHu9h6cz5yXoOqczm62ETfYuON17zv0KdgV1Q+UvW'
        'nzOZ8PODvGyDFle+sNCfIXtcobZEOmJzd1SfMQca5msOJeT4Y/kPnf5R5mLYvXmfKK9Qe/8AdHqY'
        'e6H+u+y9SZH+cDwELj2FozP8f2AcMD3jmPPdDU+gvZoyXv7vvyK2oldU8xHqT+Iylgnid4iLjLaM'
        'LGGjsEeMp1kVGmlXX5hJ0s6Fnxve0aBiV+YQ0sT4jF3B7SOFz5GGli9ph0v0ZUKhvojHytDT5h47'
        '6RYz0839nbre0pOuphPH4j/9f3FqUmXuHTlC0+YPDkxu8XLsYjitbMLQ8PsSuMadTQ23XnJ0M19p'
        'x9ye0Lz+hj0MXtOPuNeI0sl4BZLwCyXgFhQQGOy3jA7XZPawVdjX9+kRYHeVHI8x+E1hkpVLkeVx'
        'fAOUvFw7S/P/ACDtXsQAbSg2en3hY+8vgeI+sJY63jyDBxaye5nVS/nocGoCTc7+e4+fOZ3fM7fD'
        'a5fz9xBV4H+vKDj2COenUi0GSzoUk+QbxDskB2aaOEZtSVQfMxA+m+UomcsyjytvyL70KfD2h/vD'
        'LTB8N7fSVcY+ZhKOXNtL3V6v9l9zn42q1Rs2YAjQKLBQOQA3Q1XzCWBRrRKikYgrow84tCfIFxE8'
        'e2RD+1L19ItDNfbMfS/QO2PBGP0i0+ZXjt8oMmdvk9TCl3DxMr5Q+4bvyUesKiF530S9SZGO8i3K'
        '0droPw8rfvNV8hauHvquhgpdyMvDW7g6EFdk7wuOf849KfIz8bLi2mrLBjF6+kNDNFxuPz9B9seC'
        'N9JNeZr4z6Rf2JtG+T1IhS7i8TJ/b90DM/JfUwpBqzdl6gdGO8rbwgmlyJlCc9pNen+RRgwToSJS'
        'yMylwUHyZoWoyd5bjnHSfIlZMmLaUdi+niVPG3QyHFo6IcRCfUtzDnEa6kKayj4h6x0yXlguqEfE'
        'LbffwBhpZPjw7nPq1AfhJ8o0mupjPLGW2lv6FOxBPdKiXqo51gjJ/C0S7rpvEPdYXmx7c0XXmZ12'
        'GAWC8AsMBjU4DRZGMCwEjRQxb0wQraHevA+Uak0Z5MMJ7yW5nq1MxudIioqlRUyg79YXQSipbNFJ'
        'okd0+UrV3Od4JRdwYM78dBzsI6j0I15k/e2XyLFUn4z5Wkt10Nowcvxv7B2XMt6xaivBXVv1DsV5'
        'X8zDWx+z4/42EUlHwiLUy1hxr8KHtEaUnsytqA4aHgZSm+phLh4V7uzEFZl7wuOcrSnyMlmy4/jV'
        'ouTEKeNvGQ4tHRDiIS6jGuvOGllePj7i7YdT5GGlh48el+jJteSn6QrzDxn0i/sQu3yepEKXcTnk'
        'a+H1YmwB3qAeFo9TXIy9njJNyik/IT30+8JXusz/ANbF5osTFA79JLgzWHFwlz2H2684tLNPHx9w'
        'bYdT5GGkXjR6X6MZKuvdP0hQ/Ff9rNG3Py+pEKQa5v8AD9ypqYbeAvhKUq5GMsGt+8kvkVmjl1Hv'
        'W4Wj12ZvhnD3lv5FiYxRoVy+UTi+hcOIgtpKi41gRoZFHSpprYyOdYxNikwohtClxzEdMnxIdyRD'
        'JGIkBhvABkgNMeBVhEAIYAVREkEB2GAAIvvgDSaplRo21U2l6u5zPA4u4MU1mG9YaUyXnyR2cSxG'
        'J4iJpI1jOc1aaDlb5vpFa7F6cj/F9ibM/MYal2Dw31kw7EcST5mGoPAj1b9RlQDcJLbZpHHGKpCP'
        'h1PC3hKU2jKfDQkJqm4XWVtLmZVPD8KtFtPEg9DJcGjbHxMJeRbeSb2AuIUJyS5sG1HMR0yfFh3B'
        'tR19DDSxeLH+JlVQBvhPpaUrXUymoT/CxTSK6p5iPVfMzeGWPfGFcTwYWg4dio8VvU1RaGvukUdC'
        'mnug5oUPUDadY6IeSPcBq9YULxYiMwO8X8o1sRKUZc1ZXsuRIlau5h4L5xdCkEd7XzMez5ENShvP'
        'cdSp5SXaNYPFLkh7DlJtm2ldiXgFkvALJACQAIMB2MHgPUTaQCybSAWLEIN4DJeMLDEMkBhjApej'
        'xBsZSl3OaeDfVF7i7Yrowj0p8iFnnB1NBGIvuBicKLXFKTpIfO3y/WTSNPEyP8P3Jdugh7oXl8g2'
        'b5vpC0Osj/F9gZD8xha7B4cusmR6QPCCk0E8MJFTUCNb7uEvUmc0uHlHdMalWB0IsYnFl4s8Hs1T'
        'NEg7NiXgFgjFZIgsVgDvjREoxlsylqI4EiWpPqcssEb910KGy6EX6wrVyIUvCdSVlyuDuktNHVCc'
        'ZLYaIsEBEgFkgIremPCUmzGeODFAI3HSPYhKa+Fn/9k='
    ),
    'display_image19.jpg': (
        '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'
        'EFhVQUUQMEyiiCKFRRAFFFEH/9k='
    ),
    'display_image2.png': (
        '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'
        'AAAAAElFTkSuQmCC'
    ),
    'display_image3.jpg': (
        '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'
    ),
    'display_image4.jpg': (
        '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'
        'BAYIgAaCCA//2Q=='
    ),
    'display_image5.png': (
        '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'
    ),
    'display_image6.png': (
        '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'
        'rkJggg=='
    ),
    'display_image7.jpg': (
        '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'
    ),
    'display_image8.jpg': (
        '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'
        'nX1IVHRQO2wA9f4k17pRd0pSlEf/2Q=='
    ),
    'display_image9.jpg': (
        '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'
        'UBQBQBQBQBQBQBQBQBQBQBQBQBQBQH//2Q=='
    ),
}

if __name__ == "__main__":
    main()

