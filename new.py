import streamlit as st
from Bio import SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis
import pandas as pd
import re
import matplotlib.pyplot as plt

st.set_page_config(page_title="Thermozyme", layout="wide")

# -----------------------------
# 🔬 Feature Calculations
# -----------------------------
def aliphatic_index(seq):
    length = len(seq)
    A = seq.count('A') + seq.count('a')
    V = seq.count('V') + seq.count('v')
    I = seq.count('I') + seq.count('i')
    L = seq.count('L') + seq.count('l')
    return (A/length)*100 + 2.9*(V/length)*100 + 3.9*((I+L)/length)*100


def compute_boman(seq):
    boman_scale = {
        'A': 0.17, 'R': -0.81, 'N': -0.42, 'D': -1.23,
        'C': 0.24, 'Q': -0.58, 'E': -2.02, 'G': 0.01,
        'H': -0.96, 'I': 0.31, 'L': 0.56, 'K': -0.99,
        'M': 0.23, 'F': 1.13, 'P': -0.45, 'S': -0.13,
        'T': -0.14, 'W': 1.85, 'Y': 0.94, 'V': 0.07
    }
    total = sum([boman_scale.get(aa, 0) for aa in seq])
    return total / len(seq)


def interpret(result):
    out = []

    if result["AI"] > 90:
        out.append("Thermophilic protein")
    elif result["AI"] >= 75:
        out.append("Moderately thermostable protein")
    else:
        out.append("Mesophilic protein")

    out.append("Hydrophobic" if result["gravy"] > 0 else "Hydrophilic")
    out.append("Stable" if result["instability"] < 40 else "Unstable")
    out.append("Basic" if result["pI"] > 7 else "Acidic")
    out.append("Positively charged" if result["charge"] > 0 else "Negatively charged")

    return out


# -----------------------------
# 🔥 Thermostability Score
# -----------------------------
def compute_score(res):
    score = 0

    if res["AI"] > 90:
        score += 3
    elif res["AI"] > 75:
        score += 2

    if res["instability"] < 40:
        score += 2

    if res["gravy"] > 0:
        score += 1

    if res["aromaticity"] > 0.1:
        score += 1

    return score


def classify(score):
    if score >= 6:
        return "Highly Thermostable 🔥", "High"
    elif score >= 4:
        return "Moderately Thermostable ⚖️", "Medium"
    else:
        return "Low Stability ❄️", "Low"


# -----------------------------
# 🔬 Main Analysis
# -----------------------------
def analyze_sequence(seq):
    analysis = ProteinAnalysis(seq)

    res = {
        "Length": len(seq),
        "AI": aliphatic_index(seq),
        "gravy": analysis.gravy(),
        "instability": analysis.instability_index(),
        "pI": analysis.isoelectric_point(),
        "charge": analysis.charge_at_pH(7.0),
        "aromaticity": analysis.aromaticity(),
        "boman": compute_boman(seq)
    }

    res["interpretation"] = interpret(res)
    res["score"] = compute_score(res)
    res["classification"], res["confidence"] = classify(res["score"])

    return res
#------------------------
# MULTIPLE SEQUNECS
#--------------------

from io import StringIO

def parse_fasta_text(text):
    sequences = []
    fasta_io = StringIO(text)

    for record in SeqIO.parse(fasta_io, "fasta"):
        sequences.append((record.id, str(record.seq)))

    return sequences


# -----------------------------
# 📂 Batch Processing
# -----------------------------
def analyze_multiple(text):
    records = parse_fasta_text(text)

    results = []
    for name, seq in records:
        res = analyze_sequence(seq)
        res["ID"] = name
        results.append(res)

    return pd.DataFrame(results)
def analyze_batch(file):
    results = []
    for record in SeqIO.parse(file, "fasta"):
        res = analyze_sequence(str(record.seq))
        res["ID"] = record.id
        results.append(res)
    return pd.DataFrame(results)


# -----------------------------
# ✅ Validation
# -----------------------------
def valid_seq(seq):
    return re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWYacdefghiklmnpqrstvwy]+", seq)


# -----------------------------
# 🎨 UI
# -----------------------------
# Sidebar container
with st.sidebar:
    st.title("MENU")

    st.markdown("---")

    # About Section
    with st.expander("About"):
        st.write("""
### 🔬 What is Thermozyme?

**Thermozyme** is a sequence-based bioinformatics tool designed to **identify and screen potentially thermostable proteins** using physicochemical properties derived from amino acid sequences.

---

### ⚙️ How it Works
Thermozyme analyzes protein sequences and computes key features including:
- 🧪 **Aliphatic Index** – indicator of thermostability  
- 💧 **GRAVY (Hydrophobicity)** – reflects protein folding and stability  
- ⚖️ **Instability Index** – predicts in vitro stability  
- 🌸 **Aromaticity** – contributes to structural rigidity  
- ⚡ **pI & Net Charge** – influence solubility and interactions  
- 🔗 **Boman Index** – estimates binding potential  

These features are integrated into a **scoring system** to classify proteins into:
- 🔥 Highly Thermostable  
- ⚖️ Moderately Thermostable  
- ❄️ Low Stability  

---

### 🚀 Key Features
✔️ Single protein analysis  
✔️ Batch processing (FASTA input)  
✔️ Instant classification with confidence level  
✔️ Downloadable results (CSV format)  
✔️ Simple and user-friendly interface  

---

### 🌍 Applications
Thermozyme can be used in:
- 🧬 Enzyme engineering  
- 🏭 Industrial biotechnology  
- 💊 Drug discovery research  
- 🔬 Protein stability studies  

---

### ⚠️ Note
This is a screening tool, not a definitive predictor.

---
""")

    # 📞 Contact Section
    with st.expander("📞 Contact"):
        st.write("""
        **Team Members:**
        - HASYA JADHAV 
        📧 Email: jadhavhasya1@gmail.com 
        - DNYANESHWARI NIKAM  
        📧 Email: nikamdnyaneshwari53@gmail.com
        - PRIYADARSHINI KHER   
        📧 Email: kherpriyadarshini@gmail.com  
        """)

    # 📚 References Section
    with st.expander("📚 References"):
        st.write("""
        - Ikai, A. (1980) – Aliphatic Index and protein stability  
- Kumar S, Tsai CJ, Nussinov Rs (2000) – Thermostability of enzymes  
- Greaves RB, Warwicker J. (2007) - Maintenance of solubility in proteins
- ExPASy ProtParam Tool  
        """)

    st.markdown("---")

    st.caption("© 2026 Thermozyme")
    st.caption("VERSION 0.1")
#---------------------------------------------------------------------------------------------------------------
st.markdown(
    "<h1 style='text-align:center;color:#FF5733;'>THERMOZYME</h1>",
    unsafe_allow_html=True
)

st.markdown(
    "<h3 style='text-align:center;color:#3498DB;'>Sequence-based screening for thermostable enzymes</h3>",
    unsafe_allow_html=True
)

st.markdown("---")

tab1, tab2 = st.tabs(["Single Protein Analysis", "Batch Processing"])

# -----------------------------
# 🔹 SINGLE MODE
# -----------------------------
with tab1:
    sequence = st.text_area("Paste Protein Sequence")

    if st.button("Analyze"):
        if not sequence:
            st.warning("Please enter a sequence")
            st.stop()

        if not valid_seq(sequence):
            st.error("Invalid protein sequence")
            st.stop()

        with st.spinner("Analyzing..."):
            result = analyze_sequence(sequence)

        st.markdown("---")

        # 🔥 Banner
        st.markdown(f"""
        <div style='padding:15px;border-radius:10px;background:#1f2937;color:white;text-align:center'>
        <h3>{result['classification']}</h3>
        <p>Confidence: {result['confidence']}</p>
        </div>
        """, unsafe_allow_html=True)

        st.markdown("### 📊 Key Metrics")

        c1, c2, c3 = st.columns(3)
        c1.metric("Aliphatic Index", round(result["AI"],2))
        c2.metric("GRAVY", round(result["gravy"],3))
        c3.metric("Instability", round(result["instability"],2))

        c4, c5, c6 = st.columns(3)
        c4.metric("pI", round(result["pI"],2))
        c5.metric("Charge", round(result["charge"],2))
        c6.metric("Aromaticity", round(result["aromaticity"],3))

        # 📈 Feature Visualization
        st.markdown("### 📈 Feature Visualization")

        fig, ax = plt.subplots()
        labels = ["AI", "GRAVY", "Instability", "Aromaticity"]
        values = [
            result["AI"],
            result["gravy"],
            result["instability"],
            result["aromaticity"]
        ]

        bars=ax.bar(labels, values)

        # 🔢 Add values on top of bars
        for bar in bars:
            height = bar.get_height()
            ax.text(
                bar.get_x() + bar.get_width() / 2,
                height,
                f'{round(height, 2)}',
                ha='center',
                va='bottom'
            )
        ax.set_title("Protein Feature Distribution")

        st.pyplot(fig)

        # 🧠 Interpretation
        st.markdown("### 🧠 Interpretation")
        for i in result["interpretation"]:
            st.write("✔️", i)

        # 📥 Download
        df_single = pd.DataFrame([{
            "Length": result["Length"],
            "Aliphatic_Index": result["AI"],
            "GRAVY": result["gravy"],
            "Instability_Index": result["instability"],
            "pI": result["pI"],
            "Net_Charge_pH7": result["charge"],
            "Aromaticity": result["aromaticity"],
            "Boman_Index": result["boman"],
            "Score": result["score"],
            "Classification": result["classification"],
            "Confidence": result["confidence"]
        }])

        st.download_button(
            label="⬇️ Download Results (CSV)",
            data=df_single.to_csv(index=False),
            file_name="thermozyme_single_result.csv",
            mime="text/csv"
        )

# -----------------------------
# 🔹 BATCH MODE
# -----------------------------
with tab2:
    st.subheader("Paste FASTA Sequences")

    multi_input = st.text_area(
        "Enter one or more sequences (FASTA format)",
        height=200,
        placeholder=">protein1\nMKTAYIAK...\n>protein2\nGAVLIL..."
    )
    if st.button("Analyze Sequences"):
        if not multi_input.strip():
            st.warning("Please enter sequences")
            st.stop()

        with st.spinner("Processing multiple sequences..."):
            df_multi = analyze_multiple(multi_input)

        st.success(f"Analyzed {len(df_multi)} sequences")

        st.dataframe(df_multi)

        st.download_button(
        "⬇️ Download Results (CSV)",
        df_multi.to_csv(index=False),
        "thermozyme_multi_results.csv")
