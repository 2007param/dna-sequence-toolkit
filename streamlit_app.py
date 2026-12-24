"""Bioinformatics Tool — repaired version of the original educational Streamlit app.

Run: python -m streamlit run streamlit_app.py
Dependencies: streamlit>=1.49, biopython>=1.84, pandas>=2.1, numpy>=1.26
Local accounts/forms use SQLite; no external email or analytics services are connected.
"""
import hashlib
import hmac
import os
import re
import secrets
import sqlite3
from collections import Counter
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
    # Images are optional. Missing assets must not prevent the app from loading.
    path = Path(__file__).resolve().parent / "assets" / filename
    if path.is_file():
        st.image(str(path), caption=caption, width="content")

def display_image():
    show_image('display_image.jpg', caption='Title Page')


def display_image1():
    show_image('display_image1.jpg', caption='About Us')


def display_image2():
    show_image('display_image2.png', caption='nucleotide_count_page')


def display_image3():
    show_image('display_image3.jpg', caption='kmer_analysis_page')


def display_image4():
    show_image('display_image4.jpg', caption='gene_finding_page')


def display_image5():
    show_image('display_image5.png', caption='hamming_distance_page')


def display_image6():
    show_image('display_image6.png', caption='reverse_complement_page')


def display_image7():
    show_image('display_image7.jpg', caption='gc_content_page')


def display_image8():
    show_image('display_image8.jpg', caption='transcription_page')


def display_image9():
    show_image('display_image9.jpg', caption='translation_page')


def display_image10():
    show_image('display_image10.png', caption='sequence_alignment_page')


def display_image11():
    show_image('display_image11.png', caption='sequence_alignment_page')


def display_image12():
    show_image('display_image12.png', caption='sequence_alignment_page')


def display_image13():
    show_image('display_image13.jpg', caption='translation_page')


def display_image14():
    show_image('display_image14.png', caption='sequence_alignment_page')


def display_image15():
    show_image('display_image15.jpg', caption='sequence_alignment_page')


def display_image16():
    show_image('display_image16.jpg', caption='sequence_alignment_page')


def display_image17():
    show_image('display_image17.png', caption='sequence_alignment_page')


def display_image18():
    show_image('display_image18.jpg', caption='sequence_alignment_page')


def display_image19():
    show_image('display_image19.jpg', caption='sequence_alignment_page')


# Define available languages
languages = {
    "English": "Welcome to the Multilingual Streamlit App!",
    "Spanish": "¡Bienvenido a la aplicación multilingüe de Streamlit!",
    "French": "Bienvenue sur l'application multilingue Streamlit!",
    "German": "Willkommen bei der mehrsprachigen Streamlit-App!",
    "Gujarati": "મલ્ટીલિંગ્યુઅલ સ્ટ્રીમલિટ એપમાં આપનું સ્વાગત છે!",
    "Hindi": "मल्टीलिंगुअल स्ट्रीमलिट ऐप में आपका स्वागत है!",
    "Chinese": "欢迎使用多语言 Streamlit 应用！",
    "Japanese": "多言語 Streamlit アプリへようこそ！"
}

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
    st.sidebar.header("Account (optional)")
    st.sidebar.caption("Local demo accounts. Do not reuse a real account password.")
    if st.session_state.get("user"):
        st.sidebar.success("Signed in as " + st.session_state["user"])
        if st.sidebar.button("Log out"):
            st.session_state.pop("user", None)
            st.rerun()
        return
    with st.sidebar.form("login_form", clear_on_submit=True):
        username = st.text_input("Username")
        password = st.text_input("Password", type="password")
        if st.form_submit_button("Login"):
            try:
                user = authenticate(username, password)
                if user:
                    st.session_state["user"] = user["username"]
                    st.rerun()
                else:
                    st.error("Invalid username or password.")
            except (OSError, sqlite3.Error):
                st.error("Local account database is unavailable.")
    st.sidebar.button("Create an account", on_click=go_to, args=("Signup Page",))

def signup_page():
    st.title("Sign Up")
    st.caption("Creates a local demo account; no email verification is sent.")
    with st.form("signup_form", clear_on_submit=True):
        username = st.text_input("Choose a Username")
        name = st.text_input("Full Name")
        email = st.text_input("Email Address")
        password = st.text_input("Password", type="password")
        confirm = st.text_input("Confirm Password", type="password")
        bio = st.text_area("Short Bio (optional)")
        if st.form_submit_button("Sign Up"):
            if password != confirm:
                st.error("Passwords do not match.")
            else:
                error = register_user(username, password, name, email, bio)
                if error:
                    st.error(error)
                else:
                    st.success("Account created! Sign in using the sidebar.")

def save_submission(kind, name="", email="", message=""):
    try:
        with closing(connect_db()) as conn, conn:
            conn.execute("INSERT INTO submissions (kind,name,email,message) VALUES (?,?,?,?)",
                         (kind, name.strip(), email.strip().lower(), message.strip()))
        return True
    except (OSError, sqlite3.Error):
        st.error("Unable to save the submission. Check the database permissions.")
        return False

def contact_page():
    st.title("Contact Us")
    st.caption("Messages are saved in the local app database. No email is sent.")
    with st.form("contact_form", clear_on_submit=True):
        name = st.text_input("Your Name")
        email = st.text_input("Your Email")
        message = st.text_area("Your Message")
        if st.form_submit_button("Submit"):
            if not name.strip() or not message.strip() or not is_valid_email(email):
                st.error("Provide a name, valid email, and message.")
            elif save_submission("contact", name, email, message):
                st.success("Message saved locally.")

def feedback_page():
    st.title("Feedback")
    st.caption("Feedback is stored locally; do not include sensitive information.")
    with st.form("feedback_form", clear_on_submit=True):
        feedback = st.text_area("Share your thoughts")
        if st.form_submit_button("Submit Feedback"):
            if not feedback.strip():
                st.error("Enter feedback before submitting.")
            elif save_submission("feedback", message=feedback):
                st.success("Thank you! Feedback saved locally.")

def newsletter_page():
    st.title("Newsletter Signup")
    st.caption("Stores an opt-in locally. No newsletter delivery service is connected.")
    with st.form("newsletter_form", clear_on_submit=True):
        email = st.text_input("Enter your email")
        if st.form_submit_button("Subscribe"):
            if not is_valid_email(email):
                st.error("Please enter a valid email address.")
            else:
                try:
                    with closing(connect_db()) as conn, conn:
                        conn.execute("INSERT OR IGNORE INTO newsletter(email) VALUES (?)",
                                     (email.strip().lower(),))
                    st.success("Newsletter preference saved locally.")
                except (OSError, sqlite3.Error):
                    st.error("Unable to save subscription.")

def unsubscribe_page():
    st.title("Unsubscribe")
    st.caption("Removes the address from the local demo subscription list.")
    with st.form("unsubscribe_form", clear_on_submit=True):
        email = st.text_input("Enter your email")
        if st.form_submit_button("Unsubscribe"):
            if not is_valid_email(email):
                st.error("Please enter a valid email address.")
            else:
                try:
                    with closing(connect_db()) as conn, conn:
                        deleted = conn.execute("DELETE FROM newsletter WHERE email = ?",
                                               (email.strip().lower(),)).rowcount
                    st.success("Subscription removed." if deleted else "No subscription found for that email.")
                except (OSError, sqlite3.Error):
                    st.error("Unable to update subscription.")

def try_free_page():
    st.title("Try for Free")
    st.write("All educational tools are free to use without an account.")
    st.button("Try Nucleotide Count", on_click=go_to, args=("Nucleotide Count",))

def learn_more_page():
    st.title("Learn More")
    st.write("Explore nucleotide composition, DNA and RNA, open reading frames, sequence similarity, and alignment.")
    st.button("Explore the interactive examples", on_click=go_to, args=("Interactive Page",))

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

def lead_magnet():
    st.title("Free Resource")
    st.write("Download the bioinformatics quick-reference guide.")
    st.download_button("Download guide", RESOURCE_GUIDE, "bioinformatics_guide.txt", "text/plain")

def downloadable_content():
    st.title("Downloadable Content")
    st.download_button("Download bioinformatics guide", RESOURCE_GUIDE, "bioinformatics_guide.txt", "text/plain")

def chatbot():
    st.title("Bioinformatics Chatbot")
    st.caption("Rule-based educational helper, not a generative AI model.")
    messages = st.session_state.setdefault("messages", [])
    for message in messages:
        with st.chat_message(message["role"]):
            st.write(message["text"])
    if query := st.chat_input("Ask about GC content, k-mers, transcription, translation or alignments"):
        query = query.strip()
        if not query:
            return
        topics = [
            ("gc", "GC content is the percentage of DNA bases that are G or C."),
            ("k-mer", "A k-mer is a contiguous window of k bases. The app counts overlapping windows."),
            ("kmer", "A k-mer is a contiguous window of k bases. The app counts overlapping windows."),
            ("transcri", "Transcription of a 5′→3′ coding strand replaces T with U."),
            ("translat", "Translation reads three-base codons and maps them to amino acids."),
            ("align", "Global alignment compares full sequences; local alignment finds the best matching region."),
            ("hamming", "Hamming distance counts mismatches between equal-length sequences."),
            ("complement", "The reverse complement reverses DNA and swaps A with T and C with G."),
            ("gene", "Gene Finding scans candidate ORFs starting at ATG and ending at an in-frame stop codon."),
        ]
        response = next((answer for keyword, answer in topics if keyword in query.lower()),
                        "I can explain GC content, k-mers, transcription, translation, alignment, Hamming distance, reverse complements and candidate ORFs.")
        messages.extend([{"role": "user", "text": query}, {"role": "assistant", "text": response}])
        st.rerun()
    if st.button("Clear chat"):
        messages.clear()
        st.rerun()

def footer():
    st.divider()
    st.caption("Bioinformatics Tool • Educational project. Results are not clinical interpretations.")

def go_to(page):
    st.session_state["page_choice"] = page

def top_navigation():
    cols = st.columns(4)
    for col, (label, page) in zip(cols, [
        ("Home", "Title Page"), ("DNA Tools", "Nucleotide Count"),
        ("Alignments", "Global Alignment"), ("Learn More", "Learn More")
    ]):
        col.button(label, key="nav_" + page, on_click=go_to, args=(page,), width="stretch")

def search_bar(pages):
    query = st.sidebar.text_input("Search pages", placeholder="e.g. GC content")
    if query.strip():
        results = [page for page in pages if query.lower().strip() in page.lower()]
        if not results:
            st.sidebar.caption("No matching pages.")
        for result in results:
            st.sidebar.button(result, key="search_" + result, on_click=go_to, args=(result,))

def error_404():
    st.error("Page not found.")
    st.button("Back home", on_click=go_to, args=("Title Page",))

def add_social_sharing_buttons():
    # The original deployment URL is not assumed to be this deployment.
    # A verified public app URL can be configured by the app owner.
    url = os.environ.get("BIO_APP_PUBLIC_URL", "")
    if url.startswith("https://"):
        from urllib.parse import quote
        st.link_button("Share on LinkedIn", "https://www.linkedin.com/sharing/share-offsite/?url=" + quote(url, safe=""))

def apply_background_color(color):
    # Keep original page colors as a narrow accent, not a full-screen low-contrast background.
    st.markdown(f"<div style='height:5px;border-radius:4px;background-color:{color};margin-bottom:1rem'></div>",
                unsafe_allow_html=True)

def high_contrast_css():
    return """<style>.stApp, [data-testid="stSidebar"] {background: #111 !important; color: #fff !important;}
    .stApp p, .stApp h1, .stApp h2, .stApp h3, [data-testid="stWidgetLabel"] p {color: #fff !important;}</style>"""

def large_text_css():
    return """<style>.stApp p, .stApp label, .stApp button {font-size: 1.2rem !important;}</style>"""

def gray_scale_css():
    return """<style>.stApp {filter: grayscale(1);}</style>"""

def homepage():
    st.title("Welcome to Bioinformatics Tool 🧬")
    st.write("An educational toolkit for DNA sequence analysis, alignment and interactive biology simulations.")
    st.button("Get Started", on_click=go_to, args=("Nucleotide Count",))
    cols = st.columns(3)
    cols[0].subheader("Sequence analysis")
    cols[0].write("Count nucleotides, evaluate GC content and find k-mers.")
    cols[1].subheader("Compare DNA")
    cols[1].write("Compare sequences and perform local or global alignments.")
    cols[2].subheader("Explore biology")
    cols[2].write("Transcribe, translate and explore simulated gene expression.")

def interactive_page():
    st.caption("All datasets here are synthetic, reproducible educational demonstrations, not experimental measurements.")
    rng = np.random.default_rng(10)
    # Gene Expression Visualization Section
    st.header("Gene Expression Visualization")
    
    # Select gene to view
    genes = ["Gene A", "Gene B", "Gene C", "Gene D"]
    selected_gene = st.selectbox("Select Gene", genes)
    
    # Simulate gene expression data (expression levels of genes over time or conditions)
    time_points = ["Condition 1", "Condition 2", "Condition 3", "Condition 4", "Condition 5"]
    data = {
        "Gene A": rng.random(5) * 10,
        "Gene B": rng.random(5) * 10,
        "Gene C": rng.random(5) * 10,
        "Gene D": rng.random(5) * 10,
    }
    
    df = pd.DataFrame(data, index=time_points)
    
    # Display the selected gene's expression data as a line chart
    st.subheader(f"{selected_gene} Expression Across Conditions")
    st.line_chart(df[selected_gene])

    # Protein Concentration Visualization Section
    st.header("Protein Concentration Over Time")
    
    # Interactive sliders for protein concentration model
    initial_concentration = st.slider("Initial Protein Concentration", 1, 20, 10)
    decay_rate = st.slider("Decay time constant (minutes)", 1, 100, 50)
    
    # Simulate protein concentration levels over time (exponential decay)
    time_points = np.arange(0, 100, 1)  # Time from 0 to 100 minutes
    protein_concentration = initial_concentration * np.exp(-time_points / decay_rate)
    
    # Display the protein concentration data as a line chart
    st.subheader("Protein Concentration vs. Time")
    st.line_chart(pd.DataFrame(protein_concentration, index=time_points, columns=["Concentration"]))

    # Random Walk Simulation for Molecular Diffusion
    st.header("Molecular Diffusion Simulation (Random Walk)")
    
    # Set interactive parameters for the simulation
    steps = st.slider("Number of steps", 10, 500, 100)
    step_size = st.slider("Step size (movement per step)", 1, 10, 2)
    
    # Simulate a random walk (molecule diffusion)
    walk = np.concatenate(([0], np.cumsum(rng.choice([-step_size, step_size], size=steps))))
    
    # Display the random walk as a line chart
    st.subheader("Random Walk Simulation of Molecule Diffusion")
    st.line_chart(walk)

    # DNA Sequence Base Composition Visualization
    st.header("DNA Sequence Base Composition")
    
    # Input DNA sequence
    dna_sequence = st.text_area("Enter DNA Sequence", "ATGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCGATCGTACG")
    
    # Count base compositions (A, T, C, G)
    try:
        base_composition = get_nucleotide_count(dna_sequence)
    except ValueError as exc:
        base_composition = None
        st.warning(str(exc))
    
    # Display the base composition as a bar chart
    st.subheader("Base Composition of DNA Sequence")
    if base_composition is not None:
        st.bar_chart(pd.DataFrame({"Count": base_composition}))

    # Gene Clustering Visualization Section
    st.header("Simulated Gene Expression Matrix (no clustering)")
    
    # Adjust number of genes and conditions
    num_genes = st.slider("Number of Genes", 1, 10, 5)
    num_conditions = st.slider("Number of Conditions", 1, 10, 4)
    
    # Simulate gene expression data
    genes = [f"Gene {i+1}" for i in range(num_genes)]
    conditions = [f"Condition {i+1}" for i in range(num_conditions)]
    expression_data = rng.random((num_genes, num_conditions)) * 10  # Random data
    
    # Convert the data to a pandas DataFrame for better visualization
    df = pd.DataFrame(expression_data, index=genes, columns=conditions)
    
    # Display the data as a table
    st.subheader("Gene Expression Data")
    st.dataframe(df)
    
    # Optionally, visualize the data using simple color formatting
    st.subheader("Gene Expression Color-Coded Table")
    styled_df = df.style.map(lambda val: 'background-color: yellow' if val > 8 else '')
    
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
    return SequenceMatcher(None, seq1, seq2, autojunk=False).ratio() * 100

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

def title_page():
    apply_background_color("#D6EAF8")
    homepage()
    display_image()

def about_us_page():
    st.title("About Us")
    st.write("This educational bioinformatics project helps students explore DNA sequence analysis and comparisons.")
    display_image1()
    st.button("Contact", on_click=go_to, args=("Contact Us",))

def nucleotide_count_page():
    apply_background_color("#FFC0CB")
    st.header("Nucleotide Count")
    sequence = st.text_area("Enter a DNA sequence:", key="nucleotide_input")
    if sequence:
        try:
            counts = get_nucleotide_count(sequence)
            cols = st.columns(4)
            for col, (base, count) in zip(cols, counts.items()):
                col.metric(base, count)
            st.bar_chart(pd.DataFrame({"Count": counts}))
        except ValueError as exc:
            st.error(str(exc))
    display_image2()

def kmer_analysis_page():
    apply_background_color("#008000")
    st.header("K-mer Analysis")
    sequence = st.text_area("Enter a DNA sequence:", key="kmer_input")
    k = st.number_input("Enter the value of k:", min_value=1, max_value=100, value=3, step=1)
    if sequence:
        try:
            kmers = kmer_analysis(sequence, int(k))
            table = pd.DataFrame(kmers.items(), columns=["K-mer", "Count"]).sort_values("Count", ascending=False)
            st.dataframe(table, hide_index=True, width="stretch")
            st.download_button("Download k-mer counts", table.to_csv(index=False), "kmers.csv", "text/csv")
        except ValueError as exc:
            st.error(str(exc))
    display_image3()

def gene_finding_page():
    apply_background_color("#00FF00")
    st.header("Gene Finding")
    st.caption("Candidate open reading frames on the provided 5′→3′ strand only; not confirmed genes. Coordinates are 1-based and inclusive.")
    sequence = st.text_area("Enter a DNA sequence:", key="gene_input")
    if sequence:
        try:
            genes = find_genes(sequence)
            if genes:
                df = pd.DataFrame(genes, columns=["Start", "Stop (inclusive)", "Frame"])
                df["Length (nt)"] = df["Stop (inclusive)"] - df["Start"] + 1
                st.dataframe(df, hide_index=True, width="stretch")
            else:
                st.info("No complete ATG-to-stop open reading frames were found.")
        except ValueError as exc:
            st.error(str(exc))
    display_image4()

def hamming_distance_page():
    apply_background_color("#D3D3D3")
    st.header("Hamming Distance")
    seq1 = st.text_area("Enter a DNA sequence:", key="hamming_seq1")
    seq2 = st.text_area("Enter another DNA sequence:", key="hamming_seq2")
    if seq1 and seq2:
        try:
            st.metric("Hamming Distance", hamming_distance(seq1, seq2))
        except ValueError as exc:
            st.error(str(exc))
    display_image5()

def reverse_complement_page():
    apply_background_color("#FFD700")
    st.header("Reverse Complement")
    sequence = st.text_area("Enter a DNA sequence (5′→3′):", key="reverse_input")
    if sequence:
        try:
            st.code(reverse_complement(sequence), language=None)
        except ValueError as exc:
            st.error(str(exc))
    display_image6()

def gc_content_page():
    apply_background_color("#A52A2A")
    st.header("GC Content")
    sequence = st.text_area("Enter a DNA sequence:", key="gc_input")
    if sequence:
        try:
            st.metric("GC Content", f"{gc_content(sequence):.2f}%")
        except ValueError as exc:
            st.error(str(exc))
    display_image7()

def transcription_page():
    apply_background_color("#FFA500")
    st.header("Transcription")
    strand = st.radio("Input strand (written 5′→3′)", ["Coding strand", "Template strand"])
    sequence = st.text_area("Enter a DNA sequence:", key="transcription_input")
    if sequence:
        try:
            st.write("RNA sequence (5′→3′)")
            st.code(transcription(sequence, "coding" if strand == "Coding strand" else "template"), language=None)
        except ValueError as exc:
            st.error(str(exc))
    display_image8()

def translation_page():
    apply_background_color("#FAD7A0")
    st.header("Translation")
    st.caption("Enter coding DNA or RNA in the 5′→3′ direction. * denotes a stop codon. Translation is a frame-wise codon display, not protein prediction.")
    sequence = st.text_area("Enter a DNA or RNA sequence:", key="translation_input")
    frame = st.selectbox("Reading frame", [1, 2, 3])
    if sequence:
        try:
            protein = translation(sequence, frame - 1)
            if not protein:
                st.warning("There is no complete codon in this frame.")
            else:
                st.code(protein, language=None)
            remaining = len("".join(sequence.split())) - (frame - 1)
            if remaining > 0 and remaining % 3:
                st.caption("Trailing incomplete codon ignored.")
        except ValueError as exc:
            st.error(str(exc))
    display_image9()

def sequence_alignment_page():
    apply_background_color("#808000")
    st.header("Sequence Alignment — similarity")
    st.caption("This original tool compares matching text blocks; use Global or Local Alignment for scored biological alignments.")
    seq1 = st.text_area("Enter a DNA sequence:", key="similarity_seq1")
    seq2 = st.text_area("Enter another DNA sequence:", key="similarity_seq2")
    if seq1 and seq2:
        try:
            st.metric("Sequence similarity ratio", f"{sequence_alignment(seq1, seq2):.2f}%")
        except ValueError as exc:
            st.error(str(exc))
    display_image10()

def alignment_page(mode):
    st.header(f"{mode.title()} Sequence Alignment")
    st.caption("Match +2, mismatch −1, gap open −2, gap extension −0.5. Shows one optimal alignment. Limit: 2,000 bases per input.")
    seq1 = st.text_area("Enter a DNA sequence:", key=mode+"_seq1")
    seq2 = st.text_area("Enter another DNA sequence:", key=mode+"_seq2")
    if seq1 and seq2:
        try:
            result = align_sequences(seq1, seq2, mode)
            if result is None:
                st.info("No positive-scoring local alignment was found.")
            else:
                st.metric("Alignment score", f"{result.score:g}")
                st.code(str(result), language=None)
        except ValueError as exc:
            st.error(str(exc))

def global_alignment_page():
    apply_background_color("#E0FFFF")
    alignment_page("global")
    display_image11()

def local_alignment_page():
    apply_background_color("#FFDEAD")
    alignment_page("local")
    display_image12()

def testimonials_page():
    st.title("Testimonials & Case Studies")
    st.info("No verified user testimonials or published case studies have been supplied.")
    st.write("Example applications: comparing DNA fragments, counting k-mers, and exploring nucleotide composition.")
    display_image13()

def certifications_page():
    st.title("Certifications & Partnerships")
    st.info("No certifications or partnerships have been verified for this educational project.")

def faqs_page():
    st.title("FAQs")
    st.write("""
**Is the tool free?** Yes, all educational analysis tools are available without logging in.

**Can I analyze whole genomes?** No. This app accepts small plain DNA sequences; the alignment tools limit inputs to 2,000 bases.

**Is this clinical software?** No. Use public or synthetic sequences, not personal or clinical data.
""")
    display_image15()

def security_page():
    st.title("Security")
    st.write("""
- Demo account passwords are salted and hashed with PBKDF2-HMAC-SHA256.
- Local SQLite storage uses parameterized queries.
- Do not use this demo for sensitive or clinical information. It has not undergone a security audit and is not a production authentication system.
- Transport encryption, backups and access controls depend on how the app is deployed.
""")
    display_image16()

def privacy_policy():
    st.title("Privacy")
    st.write("""
Sequence analyses are processed by the Streamlit server, and are not intentionally written to the local database by this app. Account details, form submissions and newsletter opt-ins are stored in a local SQLite file. No external analytics or mail service is configured. The local app operator can access that file; hosting providers may also maintain logs. Use synthetic or public data and a unique demo password.
""")
    display_image17()

def terms_of_service():
    st.title("Terms of Use")
    st.write("This educational tool is provided for learning and experimentation. Do not submit confidential, personal or clinical sequence data. Verify results independently before using them for research or other decisions.")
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
}

def main():
    st.set_page_config(page_title="Bioinformatics Tool", page_icon="🧬", layout="wide")
    if "page_choice" not in st.session_state:
        st.session_state["page_choice"] = "Title Page"
    st.sidebar.title("Bioinformatics Tool")
    selected_language = st.sidebar.selectbox("Welcome language", list(languages))
    st.sidebar.caption("Changes the welcome message only; tools are in English.")
    if selected_language != "English":
        st.sidebar.write(languages[selected_language])
    search_bar(PAGES)
    top_navigation()
    page = st.sidebar.radio("Select a page:", list(PAGES), key="page_choice")
    with st.sidebar.expander("Accessibility Settings"):
        if st.checkbox("Enable High Contrast Mode"):
            st.markdown(high_contrast_css(), unsafe_allow_html=True)
        if st.checkbox("Enable Larger Text"):
            st.markdown(large_text_css(), unsafe_allow_html=True)
        if st.checkbox("Enable Grayscale Mode"):
            st.markdown(gray_scale_css(), unsafe_allow_html=True)
    authentication_sidebar()
    page_function = PAGES.get(page, error_404)
    page_function()
    add_social_sharing_buttons()
    footer()

if __name__ == "__main__":
    main()

