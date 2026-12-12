import os
import sys
if sys.platform.startswith("linux"):
    os.environ.setdefault("QTWEBENGINE_CHROMIUM_FLAGS", "--disable-gpu-compositing --ignore-gpu-blocklist")
from PySide6.QtWebEngineCore import QWebEnginePage


def _gcms_verisi_ayikla(pub_list, ai_model=""):
    import xml.etree.ElementTree as ET
    import urllib.request
    import pandas as pd
    satirlar = []
    gorulen = set()

    for article in pub_list:
        medline = article.get("MedlineCitation", {})
        pmid = str(medline.get("PMID", ""))
        art = medline.get("Article", {})
        ozet = " ".join(re.sub(r"<[^>]+>", "", str(p)) for p in art.get("Abstract", {}).get("AbstractText", []))

        pmcid = ""
        for aid in article.get("PubmedData", {}).get("ArticleIdList", []):
            if getattr(aid, "attributes", {}).get("IdType") == "pmc":
                pmcid = str(aid)
                break

        tablo_bulundu = False
        if pmcid:
            try:
                pmc_num = pmcid.replace("PMC", "")
                url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id={pmc_num}&retmode=xml"
                with urllib.request.urlopen(url, timeout=15) as resp:
                    xml_data = resp.read()
                root = ET.fromstring(xml_data)
                for tbl in root.findall(".//table-wrap"):
                    baslik_txt = "".join(tbl.itertext()).lower()
                    if not any(k in baslik_txt for k in ("composition", "constituent", "gc-ms", "gc/ms", "essential oil", "volatile", "compound", "retention")):
                        continue
                    rows = tbl.findall(".//tr")
                    if len(rows) < 3:
                        continue
                    headers = ["".join(c.itertext()).strip().lower() for c in rows[0].findall("./*")]
                    c_ad = next((i for i, h in enumerate(headers) if any(x in h for x in ("compound", "constituent", "component", "name", "identification"))), -1)
                    c_al = next((i for i, h in enumerate(headers) if any(x in h for x in ("%", "area", "content", "composition", "rel", "amount"))), -1)
                    c_rt = next((i for i, h in enumerate(headers) if any(x in h for x in ("rt", "ri", "retention", "ki"))), -1)
                    if c_ad != -1 and c_al != -1:
                        for tr in rows[1:]:
                            cells = ["".join(c.itertext()).strip() for c in tr.findall("./*")]
                            if len(cells) <= max(c_ad, c_al):
                                continue
                            ad = re.sub(r"^[0-9.\s\-]+", "", cells[c_ad]).strip()
                            al_raw = cells[c_al].replace(",", ".").replace("%", "").strip()
                            m_num = re.search(r"([0-9]+(?:\.[0-9]+)?)", al_raw)
                            if ad and len(ad) > 2 and m_num and not any(w in ad.lower() for w in ("total", "monoterpene", "sesquiterpene", "identified", "grouped")):
                                val = float(m_num.group(1))
                                if 0.01 <= val <= 100.0:
                                    rt_val = cells[c_rt] if (c_rt != -1 and len(cells) > c_rt) else "-"
                                    anahtar = (ad.lower(), pmid)
                                    if anahtar not in gorulen:
                                        gorulen.add(anahtar)
                                        satirlar.append({"Compound": ad, "Area (%)": val, "RT / RI": rt_val, "PMID": pmid, "Kaynak": f"PMC Tam Metin ({pmcid})"})
                                        tablo_bulundu = True
            except Exception:
                pass

        if not tablo_bulundu and ozet:
            for m in re.finditer(r"([A-Za-z0-9\-\,\(\)]{3,40})\s*[\(\[]?\s*([0-9]{1,2}(?:\.[0-9]{1,2})?)\s*%", ozet):
                ad = m.group(1).strip(" ,.;:()")
                val = float(m.group(2))
                if ad.lower() not in ("and", "the", "with", "of", "in", "at", "by", "from", "to", "for", "were", "was", "than", "more", "less", "about", "over", "under", "around", "only", "both", "each", "such", "high", "low", "main", "major", "minor", "unknown", "unidentified", "trace") and 0.05 <= val <= 100.0:
                    anahtar = (ad.lower(), pmid)
                    if anahtar not in gorulen:
                        gorulen.add(anahtar)
                        satirlar.append({"Compound": ad, "Area (%)": val, "RT / RI": "-", "PMID": pmid, "Kaynak": "PubMed Özet"})
            bilinenler = re.findall(r"\b(carvacrol|thymol|p-cymene|gamma-terpinene|γ-terpinene|linalool|borneol|eucalyptol|1,8-cineole|camphor|alpha-pinene|α-pinene|beta-pinene|β-pinene|limonene|myrcene|terpinen-4-ol|caryophyllene|beta-caryophyllene|spathulenol|eugenol|menthol|menthone|rosmarinic acid|caffeic acid|quercetin|luteolin|apigenin)\b", ozet, flags=re.IGNORECASE)
            for b in bilinenler:
                anahtar = (b.lower(), pmid)
                if anahtar not in gorulen:
                    gorulen.add(anahtar)
                    satirlar.append({"Compound": b.lower(), "Area (%)": 0.0, "RT / RI": "-", "PMID": pmid, "Kaynak": "PubMed Özet (Ana Bileşen)"})

    if not satirlar:
        return pd.DataFrame(columns=["Compound", "Area (%)", "RT / RI", "PMID", "Kaynak"])
    df_out = pd.DataFrame(satirlar)
    yunan_map = {"α-": "alpha-", "β-": "beta-", "γ-": "gamma-", "δ-": "delta-", "α": "alpha", "β": "beta", "γ": "gamma"}
    def _temiz_bilesik(s):
        s = str(s).strip()
        for k, v in yunan_map.items():
            s = s.replace(k, v)
        return s
    df_out["Compound"] = df_out["Compound"].apply(_temiz_bilesik)
    df_out = df_out[~df_out["Compound"].str.lower().isin(["unknown", "unidentified", "than", "total"])]
    df_out["_key"] = df_out["Compound"].str.lower().str.strip()
    df_out = df_out.sort_values(by=["Area (%)", "Compound"], ascending=[False, True]).drop_duplicates(subset=["_key"], keep="first").drop(columns=["_key"]).reset_index(drop=True)
    return df_out



def _excel_guzel_kaydet(df, dosya_yolu):
    import pandas as pd
    import openpyxl
    from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
    from openpyxl.utils import get_column_letter

    df_temiz = df.copy()
    isim_haritasi = {
        "isim": "Bileşik Adı",
        "Compound": "Bileşik Adı",
        "Area (%)": "Alan (%)",
        "RT / RI": "RT / RI",
        "lipinski": "Lipinski Durumu",
        "cid": "PubChem CID",
        "mw": "Mol. Ağırlığı (g/mol)",
        "logp": "LogP",
        "hbd": "H-Bağ Donör",
        "hba": "H-Bağ Akseptör",
        "tpsa": "TPSA (Å²)",
        "formul": "Kapalı Formül",
        "smiles": "SMILES",
        "PMID": "PMID",
        "Kaynak": "Kaynak"
    }
    df_temiz = df_temiz.rename(columns={k: v for k, v in isim_haritasi.items() if k in df_temiz.columns})

    tercih_sirasi = [
        "Bileşik Adı", "Alan (%)", "Lipinski Durumu", "PubChem CID",
        "Mol. Ağırlığı (g/mol)", "LogP", "H-Bağ Donör", "H-Bağ Akseptör",
        "TPSA (Å²)", "Kapalı Formül", "RT / RI", "PMID", "Kaynak", "SMILES"
    ]
    mevcut_sirali = [c for c in tercih_sirasi if c in df_temiz.columns] + [c for c in df_temiz.columns if c not in tercih_sirasi]
    df_temiz = df_temiz[mevcut_sirali]

    if "PubChem CID" in df_temiz.columns:
        df_temiz["_sira"] = df_temiz["PubChem CID"].astype(str).apply(lambda x: 1 if "Bulunam" in x or x == "-" else 0)
        df_temiz = df_temiz.sort_values(by=["_sira"]).drop(columns=["_sira"]).reset_index(drop=True)

    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Sonuçlar"
    ws.freeze_panes = "A2"

    baslik_fill = PatternFill(start_color="1E3A8A", end_color="1E3A8A", fill_type="solid")
    baslik_font = Font(color="FFFFFF", bold=True, size=11)
    yesil_fill = PatternFill(start_color="DCFCE7", end_color="DCFCE7", fill_type="solid")
    kirmizi_fill = PatternFill(start_color="FEE2E2", end_color="FEE2E2", fill_type="solid")
    gri_fill = PatternFill(start_color="F3F4F6", end_color="F3F4F6", fill_type="solid")
    ince_kenar = Border(
        left=Side(style="thin", color="D1D5DB"),
        right=Side(style="thin", color="D1D5DB"),
        top=Side(style="thin", color="D1D5DB"),
        bottom=Side(style="thin", color="D1D5DB")
    )

    ws.append(list(df_temiz.columns))
    ws.row_dimensions[1].height = 26
    for col_idx in range(1, len(df_temiz.columns) + 1):
        cell = ws.cell(row=1, column=col_idx)
        cell.fill = baslik_fill
        cell.font = baslik_font
        cell.alignment = Alignment(horizontal="center", vertical="center")

    for row_data in df_temiz.itertuples(index=False):
        ws.append([None if pd.isna(v) else v for v in row_data])

    for col_idx, col_name in enumerate(df_temiz.columns, 1):
        max_len = len(str(col_name))
        for row_idx in range(2, len(df_temiz) + 2):
            c = ws.cell(row=row_idx, column=col_idx)
            c.border = ince_kenar
            c.alignment = Alignment(vertical="center")
            val_str = str(c.value or "")
            if col_name != "SMILES":
                max_len = max(max_len, len(val_str))
            if col_name == "Lipinski Durumu":
                if "Uygun (0" in val_str or "Uygun (1" in val_str:
                    c.fill = yesil_fill
                    c.font = Font(color="166534", bold=True)
                elif "Kabul Edilmez" in val_str or "Uygun Değil" in val_str:
                    c.fill = kirmizi_fill
                    c.font = Font(color="991B1B")
                elif "Veri Yok" in val_str:
                    c.fill = gri_fill
                    c.font = Font(color="6B7280")
        ws.column_dimensions[get_column_letter(col_idx)].width = min(max_len + 5, 38 if col_name != "SMILES" else 28)

    wb.save(str(dosya_yolu))



class LogWebPage(QWebEnginePage):
    def javaScriptConsoleMessage(self, level, message, lineNumber, sourceID):
        print(f"[3D-JS-LOG] Satır {lineNumber}: {message}", flush=True)

import os, re, sys, json, shutil, tempfile, subprocess, threading, webbrowser, urllib.parse, urllib.request
import io
try:
    from PySide6.QtWebEngineWidgets import QWebEngineView
    from PySide6.QtWebEngineCore import QWebEngineSettings
    from PySide6.QtCore import QSize, QUrl
    WEBENGINE_VAR = True
except Exception:
    WEBENGINE_VAR = False
import urllib.request
import urllib.parse
import matplotlib
matplotlib.use("QtAgg")
import matplotlib.pyplot as plt
from Bio import Entrez, SeqIO, Align, Phylo
from Bio.Data import CodonTable
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor
from Bio.Blast import NCBIWWW, NCBIXML
from Bio.Seq import Seq
from PySide6.QtCore import Qt, Signal, QObject
from PySide6.QtGui import QIcon, QFont
from PySide6.QtWidgets import QTreeWidget, QTreeWidgetItem
from PySide6.QtWidgets import (
    QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout, QLabel,
    QPushButton, QLineEdit, QRadioButton, QButtonGroup, QComboBox, QCheckBox,
    QSlider, QTabWidget, QScrollArea, QFrame, QTextEdit, QListWidget,
    QListWidgetItem, QSplitter, QFileDialog, QInputDialog, QMessageBox, QDialog
)

HOME_DIR = os.path.expanduser("~")
DENEY_KAYIT_DOSYASI = os.path.join(HOME_DIR, "ncbi_deneyler.json")
AYAR_KAYIT_DOSYASI = os.path.join(HOME_DIR, "ncbi_ayarlar.json")
IKON_DOSYASI = os.path.join(HOME_DIR, ".local", "share", "icons", "ncbi-istasyon.svg")

def _sistemde_ac(yol):
    try:
        if sys.platform.startswith("win"):
            os.startfile(yol)
        elif sys.platform == "darwin":
            subprocess.Popen(["open", yol])
        else:
            subprocess.Popen(["xdg-open", yol])
    except Exception as e:
        print(f"[UYARI] Dosya/klasör sistemde açılamadı ({yol}): {e}", flush=True)

def _uygulama_kok_dizini():
    if getattr(sys, "frozen", False):
        return os.path.dirname(sys.executable)
    return os.path.dirname(os.path.abspath(__file__))

def _gizli_calistir(cmd, **kwargs):
    if sys.platform.startswith("win"):
        kwargs.setdefault("creationflags", getattr(subprocess, "CREATE_NO_WINDOW", 0x08000000))
        if cmd and "obabel" in os.path.basename(str(cmd[0])).lower():
            env = dict(kwargs.get("env") or os.environ)
            bin_dir = os.path.dirname(os.path.abspath(str(cmd[0])))
            env.setdefault("BABEL_LIBDIR", bin_dir)
            for data_aday in (
                os.path.join(_uygulama_kok_dizini(), "share", "openbabel"),
                os.path.join(os.path.dirname(bin_dir), "share", "openbabel"),
            ):
                if os.path.isdir(data_aday):
                    env.setdefault("BABEL_DATADIR", data_aday)
                    break
            kwargs["env"] = env
    return subprocess.run(cmd, **kwargs)

def _mono_font(boyut=12):
    return QFont("Consolas" if sys.platform.startswith("win") else "Ubuntu Mono", boyut)

def _arac_yolu_bul(ad):
    exe_ad = f"{ad}.exe" if sys.platform.startswith("win") and not ad.lower().endswith(".exe") else ad
    bulunan = shutil.which(ad) or shutil.which(exe_ad)
    if bulunan:
        return bulunan
    uygulama_dir = _uygulama_kok_dizini()
    meipass_dir = getattr(sys, "_MEIPASS", "")
    adaylar = [
        os.path.join(uygulama_dir, "bin", exe_ad),
        os.path.join(meipass_dir, "bin", exe_ad) if meipass_dir else "",
        os.path.join(sys.prefix, "Library", "bin", exe_ad),
        os.path.join(sys.prefix, "Scripts", exe_ad),
        os.path.join(sys.prefix, "bin", exe_ad),
        os.path.join(HOME_DIR, "BiyoinformatikAsistani", "bin", exe_ad),
        os.path.join(HOME_DIR, "miniforge3", "envs", "biyoinformatik", "Library", "bin", exe_ad),
        os.path.join(HOME_DIR, "miniforge3", "envs", "biyoinformatik", "bin", exe_ad),
        os.path.join(HOME_DIR, "miniforge3", "envs", "bio", "bin", exe_ad),
        os.path.join(HOME_DIR, "miniforge3", "bin", exe_ad),
    ]
    for yol in adaylar:
        if yol and os.path.exists(yol):
            return yol
    return None

VERITABANLARI = {
    "NCBI Nucleotide (DNA / RNA Dizileri)": ("ncbi", "nucleotide"),
    "NCBI Protein (Amino Asit Dizileri)": ("ncbi", "protein"),
    "UniProtKB (Swiss-Prot / TrEMBL Protein)": ("uniprot", "uniprot"),
    "RCSB PDB (3B Protein Yapıları - .pdb)": ("pdb", "pdb"),
    "NCBI Gene (Gen Lokusu ve Fonksiyon)": ("ncbi", "gene"),
    "NCBI Assembly (Tam Genom Derlemeleri)": ("ncbi", "assembly"),
    "NCBI SRA (Ham Dizileme Verileri - NGS)": ("ncbi", "sra"),
    "NCBI Taxonomy (Taksonomi ve Soy Ağacı)": ("ncbi", "taxonomy"),
    "NCBI PubMed (Bilimsel Makaleler)": ("ncbi", "pubmed")
}

def temiz_klasor_adi(metin, varsayilan="genel"):
    tr_map = str.maketrans("çğıöşüÇĞİÖŞÜ", "cgiosuCGIOSU")
    temiz = re.sub(r"[^a-zA-Z0-9._-]+", "_", metin.translate(tr_map)).strip("_")
    return temiz[:60] if temiz else varsayilan

def organizma_ayikla(baslik, ham_veri=None):
    if ham_veri and isinstance(ham_veri, dict) and ham_veri.get("org"):
        return temiz_klasor_adi(ham_veri["org"], "Bilinmeyen_Organizma")
    m = re.search(r"\[([^\]]+)\]", baslik)
    if m:
        return temiz_klasor_adi(m.group(1), "Bilinmeyen_Organizma")
    kelimeler = [re.sub(r"[,:;()]", "", k) for k in baslik.split()]
    yasak = {"mitochondrion", "mitochondrial", "complete", "genome", "chromosome", "partial", "sequence", "cds", "gene", "mrna", "rrna", "trna", "dna", "rna", "protein", "isolate", "strain", "subsp", "var"}
    if len(kelimeler) >= 2 and kelimeler[0][0].isupper() and kelimeler[1][0].islower():
        if len(kelimeler) >= 3 and kelimeler[2][0].islower() and kelimeler[2].lower() not in yasak and kelimeler[2].isalpha():
            return temiz_klasor_adi(f"{kelimeler[0]}_{kelimeler[1]}_{kelimeler[2]}", "Bilinmeyen_Organizma")
        return temiz_klasor_adi(f"{kelimeler[0]}_{kelimeler[1]}", "Bilinmeyen_Organizma")
    return "Genel_Organizma"

def fasta_diske_kaydet(ana_yol, deney_klasoru, canli_klasoru, konu_klasoru, dosya_adi, icerik):
    hedef_dizin = os.path.join(os.path.expanduser(ana_yol), deney_klasoru, canli_klasoru, konu_klasoru)
    os.makedirs(hedef_dizin, exist_ok=True)
    tam_yol = os.path.join(hedef_dizin, dosya_adi)
    with open(tam_yol, "w", encoding="utf-8") as f:
        f.write(icerik.strip() + "\n")
    return tam_yol

def deneyleri_yukle():
    if os.path.exists(DENEY_KAYIT_DOSYASI):
        try:
            with open(DENEY_KAYIT_DOSYASI, "r", encoding="utf-8") as f:
                veri = json.load(f)
                if isinstance(veri, list) and veri:
                    return veri
        except Exception:
            pass
    return ["Genel_Deney"]

def deneyleri_kaydet(liste):
    try:
        with open(DENEY_KAYIT_DOSYASI, "w", encoding="utf-8") as f:
            json.dump(liste, f, ensure_ascii=False, indent=2)
    except Exception:
        pass

def yuklu_ollama_modelleri():
    try:
        with urllib.request.urlopen("http://localhost:11434/api/tags", timeout=2) as r:
            modeller = [m["name"] for m in json.loads(r.read().decode("utf-8")).get("models", [])]
            return modeller if modeller else ["qwen3:8b"]
    except Exception:
        return ["qwen3:8b"]

def ayarlari_yukle():
    if sys.platform.startswith("win"):
        if HOME_DIR.isascii():
            varsayilan_yol = os.path.join(HOME_DIR, "Biyoinformatik_Deneyler")
        else:
            varsayilan_yol = os.path.join("C:\\", "Biyoinformatik_Deneyler")
    else:
        masaustu_tr = os.path.join(HOME_DIR, "Masaüstü")
        varsayilan_yol = os.path.join(masaustu_tr, "Deneyler") if os.path.exists(masaustu_tr) else os.path.join(HOME_DIR, "Desktop", "Deneyler")
    modeller = yuklu_ollama_modelleri()
    varsayilanlar = {
        "ana_yol": varsayilan_yol,
        "klasor_modu": "Canlı Adı / Arama Konusu",
        "veritabani": list(VERITABANLARI.keys())[0],
        "model": modeller[0],
        "email": "omer@ornek.com",
        "akilli": True,
        "refseq": True,
        "acikla": True
    }
    if os.path.exists(AYAR_KAYIT_DOSYASI):
        try:
            with open(AYAR_KAYIT_DOSYASI, "r", encoding="utf-8") as f:
                varsayilanlar.update(json.load(f))
        except Exception:
            pass
    return varsayilanlar

def ayarlari_kaydet(veri):
    try:
        with open(AYAR_KAYIT_DOSYASI, "w", encoding="utf-8") as f:
            json.dump(veri, f, ensure_ascii=False, indent=2)
    except Exception:
        pass

HIZ_ONBELLEK_DOSYASI = os.path.join(HOME_DIR, "ncbi_hizli_onbellek.json")

def onbellek_yukle():
    varsayilan = {
        "sozluk": {
            "insan": "Homo sapiens", "fare": "Mus musculus", "sican": "Rattus norvegicus",
            "defne": "Laurus nobilis", "e coli": "Escherichia coli", "ecoli": "Escherichia coli",
            "mitokondriyal": "mitochondrion", "mitokondri": "mitochondrion",
            "dnasi": "genome", "dna": "DNA", "rnasi": "RNA", "rna": "RNA",
            "proteini": "protein", "protein": "protein", "geni": "gene", "gen": "gene",
            "tam": "complete", "genomu": "genome", "genom": "genome",
            "bakteri": "bacteria", "virus": "virus", "bitki": "plant",
            "reca": "recA", "16s": "16S", "rrna": "rRNA", "mrna": "mRNA",
            "neandartel": "Homo neanderthalensis[Organism]",
            "neandertal": "Homo neanderthalensis[Organism]",
            "neanderthal": "Homo neanderthalensis[Organism]",
            "neanderthalensis": "Homo neanderthalensis[Organism]",
            "denisova": "Homo sp. Altai[Organism]",
            "denisovan": "Homo sp. Altai[Organism]",
            "erectus": "Homo erectus[Organism]",
            "habilis": "Homo habilis[Organism]",
            "sapiens": "Homo sapiens[Organism]",
            "mtdn": "mitochondrion[Title]",
            "mtdna": "mitochondrion[Title]"
        },
        "sorgu_onbellek": {},
        "aciklama_onbellek": {}
    }
    if os.path.exists(HIZ_ONBELLEK_DOSYASI):
        try:
            with open(HIZ_ONBELLEK_DOSYASI, "r", encoding="utf-8") as f:
                okunan = json.load(f)
                for k in varsayilan:
                    if k in okunan and isinstance(okunan[k], dict):
                        varsayilan[k].update(okunan[k])
        except Exception:
            pass
    return varsayilan

def onbellek_kaydet(veri):
    try:
        veri["sorgu_onbellek"] = dict(list(veri["sorgu_onbellek"].items())[-200:])
        veri["aciklama_onbellek"] = dict(list(veri["aciklama_onbellek"].items())[-500:])
        with open(HIZ_ONBELLEK_DOSYASI, "w", encoding="utf-8") as f:
            json.dump(veri, f, ensure_ascii=False, indent=2)
    except Exception:
        pass

def hizli_sorgu_coz(metin):
    ob = onbellek_yukle()
    anahtar = metin.strip().lower()
    if anahtar in ob["sorgu_onbellek"]:
        return ob["sorgu_onbellek"][anahtar], True
    tr_map = str.maketrans("çğıöşüÇĞİÖŞÜ", "cgiosuCGIOSU")
    temiz_metin = re.sub(r"[^a-zA-Z0-9\s.-]", " ", metin.translate(tr_map).lower())
    kelimeler = [k for k in temiz_metin.split() if k not in ["ve", "ile", "icin", "si", "su", "nin", "nun", "arastir", "bul", "getir"]]
    if not kelimeler:
        return metin, True
    sozluk = ob["sozluk"]
    if "homo" in kelimeler and any(x in kelimeler for x in ["neandartel", "neandertal", "neanderthal", "neanderthalensis", "denisova", "denisovan", "erectus", "habilis", "sapiens"]):
        kelimeler = [k for k in kelimeler if k != "homo"]
    bilinmeyen = [k for k in kelimeler if k not in sozluk and not re.match(r"^[a-z0-9._-]+$", k)]
    if not bilinmeyen:
        parcalar = [sozluk.get(k, k) for k in kelimeler]
        return " AND ".join(parcalar), True
    return None, False

def deney_ozet_guncelle(deney_klasoru, deney_adi, yeni_islem):
    ozet_yol = os.path.join(deney_klasoru, "deney_ozet.json")
    veri = {"deney_adi": deney_adi, "islemler": []}
    if os.path.exists(ozet_yol):
        try:
            with open(ozet_yol, "r", encoding="utf-8") as f:
                okunan = json.load(f)
                if isinstance(okunan, dict):
                    veri.update(okunan)
        except Exception:
            pass
    veri["islemler"].append(yeni_islem)
    veri["islemler"] = veri["islemler"][-30:]
    try:
        with open(ozet_yol, "w", encoding="utf-8") as f:
            json.dump(veri, f, ensure_ascii=False, indent=2)
    except Exception:
        pass

def temel_tr_en_cevir(metin):
    sozluk = {
        "insan": "Homo sapiens", "fare": "Mus musculus", "sican": "Rattus norvegicus",
        "mitokondriyal": "mitochondrion", "mitokondri": "mitochondrion",
        "dnasi": "genome", "dna": "genome", "rnasi": "RNA", "rna": "RNA",
        "proteini": "protein", "protein": "protein", "geni": "gene", "gen": "gene",
        "tam": "complete", "genomu": "genome", "genom": "genome",
        "bakteri": "bacteria", "virus": "virus", "bitki": "plant",
        "akciger": "lung", "kanser": "cancer", "kanseri": "cancer"
    }
    tr_map = str.maketrans("çğıöşüÇĞİÖŞÜ", "cgiosuCGIOSU")
    kelimeler = re.sub(r"[^a-zA-Z0-9\s-]", " ", metin.translate(tr_map).lower()).split()
    return " ".join([sozluk.get(k, k) for k in kelimeler if k not in ["ve", "ile", "icin", "si", "su", "nin", "nun"]])

def ollama_sor(prompt, model="qwen3:8b"):
    url = "http://localhost:11434/api/generate"
    veri = json.dumps({
        "model": model, "prompt": prompt + " /no_think", "stream": False,
        "options": {"num_ctx": 512, "num_predict": 180, "temperature": 0.1}
    }).encode("utf-8")
    istek = urllib.request.Request(url, data=veri, headers={"Content-Type": "application/json"})
    try:
        with urllib.request.urlopen(istek, timeout=45) as yanit:
            cevap = json.loads(yanit.read().decode("utf-8")).get("response", "").strip()
            return re.sub(r"<think>.*?</think>", "", cevap, flags=re.DOTALL).strip()
    except Exception:
        return None

def toplu_turkce_acikla(baslik_listesi, kaynak_adi, model):
    if not baslik_listesi:
        return {}
    ob = onbellek_yukle()
    sonuc = {}
    eksikler = []
    for i, b in enumerate(baslik_listesi):
        if b in ob["aciklama_onbellek"]:
            sonuc[str(i)] = ob["aciklama_onbellek"][b]
        else:
            eksikler.append((i, b))
    if not eksikler:
        return sonuc
    satirlar = "\n".join([f"{i}: {b}" for i, b in eksikler])
    prompt = f"Sen bir moleküler biyoloji uzmanısın. Aşağıdaki {kaynak_adi} kayıtlarının her birini hangi organizmaya ve hangi gene/yapıya ait olduğunu belirterek 1 kısa Türkçe cümleyle açıkla. SADECE geçerli bir JSON nesnesi döndür. Anahtarlar sıra numaraları olsun.\n{satirlar}"
    yanit = ollama_sor(prompt, model=model)
    if yanit:
        try:
            eslesme = re.search(r"\{.*\}", yanit, flags=re.DOTALL)
            if eslesme:
                yeni_map = json.loads(eslesme.group(0))
                for idx, baslik in eksikler:
                    if str(idx) in yeni_map:
                        sonuc[str(idx)] = yeni_map[str(idx)]
                        ob["aciklama_onbellek"][baslik] = yeni_map[str(idx)]
                onbellek_kaydet(ob)
        except Exception:
            pass
    return sonuc

STIL_SAYFASI = """
QMainWindow, QWidget, QDialog { background-color: #181a1f; color: #e5e7eb; font-family: "Segoe UI", "Ubuntu", "Noto Sans", sans-serif; font-size: 13px; }
QFrame#Sidebar { background-color: #1f232a; border-right: 1px solid #2e3440; }
QFrame#Card { background-color: #21252e; border: 1px solid #323846; border-radius: 10px; }
QPushButton { background-color: #2d333f; color: #f3f4f6; border: 1px solid #3e4656; border-radius: 6px; padding: 7px 14px; font-weight: 600; }
QPushButton:hover { background-color: #3b4252; }
QPushButton#Primary { background-color: #2563eb; border: none; color: white; }
QPushButton#Primary:hover { background-color: #1d4ed8; }
QPushButton#Success { background-color: #16a34a; border: none; color: white; }
QPushButton#Success:hover { background-color: #15803d; }
QPushButton#Danger { background-color: #991b1b; border: none; color: white; }
QPushButton#Danger:hover { background-color: #7f1d1d; }
QLineEdit, QComboBox, QTextEdit, QListWidget { background-color: #121418; color: #f3f4f6; border: 1px solid #374151; border-radius: 6px; padding: 7px; }
QListWidget::item { padding: 9px; border-radius: 6px; margin-bottom: 3px; }
QListWidget::item:selected { background-color: #2563eb; color: white; font-weight: bold; }
QTabWidget::pane { border: 1px solid #2e3440; border-radius: 8px; background-color: #181a1f; }
QTabBar::tab { background-color: #21252e; color: #9ca3af; padding: 9px 18px; border-top-left-radius: 6px; border-top-right-radius: 6px; margin-right: 4px; font-weight: 600; }
QTabBar::tab:selected { background-color: #2563eb; color: white; }
QScrollArea { border: none; }
"""

class AyarlarPenceresi(QDialog):
    def __init__(self, mevcut_ayarlar, parent=None):
        super().__init__(parent)
        if os.path.exists(IKON_DOSYASI):
            self.setWindowIcon(QIcon(IKON_DOSYASI))
        self.setWindowTitle("Ayarlar")
        self.setFixedWidth(440)
        self.ayarlar = dict(mevcut_ayarlar)
        duzen = QVBoxLayout(self)
        duzen.setContentsMargins(20, 20, 20, 20)
        duzen.setSpacing(10)

        lbl1 = QLabel("Ana Depo ve Klasör Düzeni")
        lbl1.setStyleSheet("font-size: 15px; font-weight: bold; color: #f9fafb;")
        duzen.addWidget(lbl1)

        yol_satir = QHBoxLayout()
        self.yol_edit = QLineEdit(self.ayarlar["ana_yol"])
        btn_sec = QPushButton("...")
        btn_sec.setFixedWidth(38)
        btn_sec.clicked.connect(self._klasor_sec)
        yol_satir.addWidget(self.yol_edit)
        yol_satir.addWidget(btn_sec)
        duzen.addLayout(yol_satir)

        self.mod_grup = QButtonGroup(self)
        for mod in ["Canlı Adı / Arama Konusu", "Sadece Canlı Adı", "Sadece Arama Konusu"]:
            rb = QRadioButton(mod)
            if mod == self.ayarlar["klasor_modu"]:
                rb.setChecked(True)
            self.mod_grup.addButton(rb)
            duzen.addWidget(rb)

        lbl2 = QLabel("Veritabanı ve Yapay Zeka")
        lbl2.setStyleSheet("font-size: 15px; font-weight: bold; color: #f9fafb; margin-top: 8px;")
        duzen.addWidget(lbl2)

        self.db_combo = QComboBox()
        self.db_combo.addItems(list(VERITABANLARI.keys()))
        self.db_combo.setCurrentText(self.ayarlar["veritabani"])
        duzen.addWidget(self.db_combo)

        self.model_combo = QComboBox()
        modeller = yuklu_ollama_modelleri()
        if self.ayarlar["model"] not in modeller:
            modeller.insert(0, self.ayarlar["model"])
        self.model_combo.addItems(modeller)
        self.model_combo.setCurrentText(self.ayarlar["model"])
        duzen.addWidget(self.model_combo)

        self.email_edit = QLineEdit(self.ayarlar["email"])
        self.email_edit.setPlaceholderText("NCBI E-posta Adresi")
        duzen.addWidget(self.email_edit)

        self.chk_akilli = QCheckBox("Doğal Türkçeyi akıllı sorguya çevir")
        self.chk_akilli.setChecked(self.ayarlar["akilli"])
        duzen.addWidget(self.chk_akilli)

        self.chk_refseq = QCheckBox("Sadece RefSeq / Doğrulanmış kayıtlar")
        self.chk_refseq.setChecked(self.ayarlar["refseq"])
        duzen.addWidget(self.chk_refseq)

        self.chk_acikla = QCheckBox("Sonuçları Türkçe açıkla (Ollama)")
        self.chk_acikla.setChecked(self.ayarlar["acikla"])
        duzen.addWidget(self.chk_acikla)

        alt_btn = QHBoxLayout()
        alt_btn.setContentsMargins(0, 10, 0, 0)
        alt_btn.addStretch()
        btn_iptal = QPushButton("İptal")
        btn_iptal.clicked.connect(self.reject)
        btn_kaydet = QPushButton("Kaydet ve Uygula")
        btn_kaydet.setObjectName("Primary")
        btn_kaydet.clicked.connect(self._kaydet)
        alt_btn.addWidget(btn_iptal)
        alt_btn.addWidget(btn_kaydet)
        duzen.addLayout(alt_btn)

    def _klasor_sec(self):
        d = QFileDialog.getExistingDirectory(self, "Ana Klasör Seç")
        if d:
            self.yol_edit.setText(d)

    def _kaydet(self):
        self.ayarlar = {
            "ana_yol": self.yol_edit.text().strip(),
            "klasor_modu": self.mod_grup.checkedButton().text(),
            "veritabani": self.db_combo.currentText(),
            "model": self.model_combo.currentText(),
            "email": self.email_edit.text().strip() or "omer@ornek.com",
            "akilli": self.chk_akilli.isChecked(),
            "refseq": self.chk_refseq.isChecked(),
            "acikla": self.chk_acikla.isChecked()
        }
        self.accept()

class SinyalKopru(QObject):
    durum = Signal(str, str)
    bitti = Signal(str, str)
    analiz_durum = Signal(str, str)
    analiz_bitti = Signal(str, str)
    ucboyut_bitti = Signal(str, str, str)
    agac_ciz = Signal(object, str)



class TopluDockingWorker(QObject):
    ilerleme = Signal(str)
    bitti = Signal(list, str)

    def __init__(self, reseptor_yol, ligand_listesi, dock_klasor, vina_bin, obabel_bin, cx, cy, cz, boyut, exh):
        super().__init__()
        self.reseptor_yol = reseptor_yol
        self.ligand_listesi = ligand_listesi
        self.dock_klasor = dock_klasor
        self.vina_bin = vina_bin
        self.obabel_bin = obabel_bin
        self.cx = cx
        self.cy = cy
        self.cz = cz
        self.boyut = boyut
        self.exh = exh
        self.durduruldu = False

    def calistir(self):
        try:
            rec_temiz = os.path.join(self.dock_klasor, "batch_reseptor_temiz.pdb")
            rec_pdbqt = os.path.join(self.dock_klasor, "batch_reseptor.pdbqt")
            with open(self.reseptor_yol, "r", encoding="utf-8", errors="replace") as f_in, open(rec_temiz, "w", encoding="utf-8") as f_out:
                for s in f_in:
                    if s.startswith("ATOM"):
                        f_out.write(s)

            _gizli_calistir([self.obabel_bin, rec_temiz, "-p", "7.4", "-xr", "-O", rec_pdbqt], capture_output=True, text=True)

            sonuclar = []
            toplam = len(self.ligand_listesi)

            for idx, (etiket, lig_yol) in enumerate(self.ligand_listesi, 1):
                if self.durduruldu:
                    break
                dosya_adi = os.path.basename(lig_yol)
                kok_ad = os.path.splitext(dosya_adi)[0]
                self.ilerleme.emit(f"[{idx}/{toplam}] Kenetleniyor: {dosya_adi} ...")

                lig_pdbqt = os.path.join(self.dock_klasor, f"tmp_{kok_ad}.pdbqt")
                out_pdbqt = os.path.join(self.dock_klasor, f"out_{kok_ad}.pdbqt")
                out_pdb = os.path.join(self.dock_klasor, f"poz_{kok_ad}.pdb")
                kompleks_pdb = os.path.join(self.dock_klasor, f"kompleks_{kok_ad}.pdb")

                mw_str, logp_str, lipinski_durum = "-", "-", "-"
                try:
                    from rdkit import Chem
                    from rdkit.Chem import Descriptors, Lipinski
                    mol = Chem.SDMolSupplier(lig_yol)[0] if lig_yol.lower().endswith(".sdf") else Chem.MolFromPDBFile(lig_yol)
                    if mol:
                        mw = Descriptors.MolWt(mol)
                        logp = Descriptors.MolLogP(mol)
                        hbd = Lipinski.NumHDonors(mol)
                        hba = Lipinski.NumHAcceptors(mol)
                        ihlal = sum([mw > 500, logp > 5, hbd > 5, hba > 10])
                        mw_str = f"{mw:.1f}"
                        logp_str = f"{logp:.2f}"
                        lipinski_durum = f"Uygun ({ihlal} ihlal)" if ihlal <= 1 else f"Uygun Değil ({ihlal} ihlal)"
                except Exception:
                    pass

                _gizli_calistir([self.obabel_bin, lig_yol, "-p", "7.4", "-O", lig_pdbqt], capture_output=True, text=True)
                if not os.path.exists(lig_pdbqt):
                    self.ilerleme.emit(f"   -> UYARI: {dosya_adi} PDBQT formatına dönüştürülemedi, atlandı.")
                    continue

                cmd = [
                    self.vina_bin,
                    "--receptor", rec_pdbqt,
                    "--ligand", lig_pdbqt,
                    "--center_x", self.cx,
                    "--center_y", self.cy,
                    "--center_z", self.cz,
                    "--size_x", self.boyut,
                    "--size_y", self.boyut,
                    "--size_z", self.boyut,
                    "--exhaustiveness", self.exh,
                    "--out", out_pdbqt
                ]
                _gizli_calistir(cmd, capture_output=True, text=True)

                vina_skorlar = []
                if os.path.exists(out_pdbqt):
                    for vs in open(out_pdbqt, "r", encoding="utf-8", errors="replace"):
                        if vs.startswith("REMARK VINA RESULT:"):
                            parcalar = vs.replace("REMARK VINA RESULT:", "").split()
                            if len(parcalar) >= 3:
                                vina_skorlar.append((len(vina_skorlar) + 1, float(parcalar[0]), parcalar[1], parcalar[2]))

                if vina_skorlar:
                    en_iyi_aff = vina_skorlar[0][1]
                    _gizli_calistir([self.obabel_bin, out_pdbqt, "-f", "1", "-l", "1", "-O", out_pdb], capture_output=True, text=True)
                    with open(kompleks_pdb, "w", encoding="utf-8") as fk:
                        for mod_no, aff, rmsd_l, rmsd_u in vina_skorlar:
                            fk.write("REMARK VINA_POZ " + str(mod_no) + " " + str(aff) + " " + str(rmsd_l) + " " + str(rmsd_u) + "\n")
                        for rs in open(rec_temiz, "r", encoding="utf-8"):
                            if rs.startswith("ATOM"):
                                fk.write(rs)
                        fk.write("TER\n")
                        atom_no = 90001
                        if os.path.exists(out_pdb):
                            for ls in open(out_pdb, "r", encoding="utf-8"):
                                if ls.startswith(("ATOM", "HETATM")) and len(ls) >= 54:
                                    atom_ad = ls[12:16].strip() or "C"
                                    atom_ad_fmt = f"{atom_ad:<4}"[:4] if len(atom_ad) == 4 else f" {atom_ad:<3}"[:4]
                                    elem = ls[76:78].strip() if len(ls) >= 78 else "".join(c for c in atom_ad if c.isalpha())[:2]
                                    fk.write(f"HETATM{atom_no:5d} {atom_ad_fmt} LIG Z 999    {ls[30:38]}{ls[38:46]}{ls[46:54]}  1.00  0.00          {elem:>2}\n")
                                    atom_no += 1
                        fk.write("END\n")

                    self.ilerleme.emit(f"   -> En İyi Skor: {en_iyi_aff:.2f} kcal/mol  |  Lipinski: {lipinski_durum}")
                    sonuclar.append({
                        "Bilesik": kok_ad,
                        "En_Iyi_Afinitesi_kcal_mol": en_iyi_aff,
                        "Mod_2_kcal_mol": vina_skorlar[1][1] if len(vina_skorlar) > 1 else None,
                        "MW_Da": mw_str,
                        "LogP": logp_str,
                        "Lipinski": lipinski_durum,
                        "Kompleks_Yolu": kompleks_pdb
                    })
                else:
                    self.ilerleme.emit(f"   -> HATA: {dosya_adi} için Vina skoru alınamadı.")

                for gecici in (lig_pdbqt, out_pdbqt, out_pdb):
                    if os.path.exists(gecici):
                        try:
                            os.remove(gecici)
                        except Exception:
                            pass

            sonuclar.sort(key=lambda x: x["En_Iyi_Afinitesi_kcal_mol"])
            self.bitti.emit(sonuclar, "")
        except Exception as e:
            self.bitti.emit([], str(e))


class MolekulTaramaWorker(QObject):
    ilerleme = Signal(int, str)
    sonuc_hazir = Signal(list)
    hata = Signal(str)

    def __init__(self, dosya_yolu):
        super().__init__()
        self.dosya_yolu = dosya_yolu
        self.durduruldu = False

    def calistir(self):
        import time
        import pandas as pd
        import pubchempy as pcp
        try:
            if self.dosya_yolu.lower().endswith(".csv"):
                df = pd.read_csv(self.dosya_yolu)
            elif self.dosya_yolu.lower().endswith((".xlsx", ".xls")):
                df = pd.read_excel(self.dosya_yolu)
            else:
                with open(self.dosya_yolu, "r", encoding="utf-8", errors="replace") as tf:
                    satirlar = [s.strip() for s in tf if s.strip()]
                df = pd.DataFrame({"Bilesik": satirlar})

            molekuller = df.iloc[:, 0].dropna().astype(str).tolist()
            toplam = len(molekuller)
            if toplam == 0:
                self.hata.emit("Dosyada taranacak molekül bulunamadı.")
                return

            sonuclar = []
            for idx, ad in enumerate(molekuller):
                if self.durduruldu:
                    break
                ad_temiz = ad.strip()
                yuzde = int(((idx + 1) / toplam) * 100)
                self.ilerleme.emit(yuzde, f"Taranıyor ({idx+1}/{toplam}): {ad_temiz}")
                sonuclar.append(self._sorgula(pcp, time, ad_temiz))
                time.sleep(0.35)

            self.sonuc_hazir.emit(sonuclar)
        except Exception as e:
            self.hata.emit(f"Tarama hatası: {str(e)}")

    def _sorgula(self, pcp, time, isim):
        for deneme in range(3):
            try:
                bilesikler = pcp.get_compounds(int(isim), "cid") if isim.isdigit() else pcp.get_compounds(isim, "name")
                if not bilesikler:
                    return {
                        "isim": isim, "cid": "Bulunamadı", "formul": "-",
                        "mw": "-", "logp": "-", "hbd": "-", "hba": "-",
                        "tpsa": "-", "lipinski": "Veri Yok", "smiles": "-"
                    }
                c = bilesikler[0]
                mw = float(c.molecular_weight) if c.molecular_weight else 0.0
                logp = float(c.xlogp) if c.xlogp is not None else 0.0
                hbd = int(c.h_bond_donor_count) if c.h_bond_donor_count is not None else 0
                hba = int(c.h_bond_acceptor_count) if c.h_bond_acceptor_count is not None else 0
                tpsa = float(c.tpsa) if c.tpsa is not None else 0.0

                ihlal = sum([mw > 500, logp > 5, hbd > 5, hba > 10])
                durum = "Uygun (0 İhlal)" if ihlal == 0 else (
                    f"Kabul Edilebilir ({ihlal} İhlal)" if ihlal == 1 else f"Uygun Değil ({ihlal} İhlal)"
                )
                return {
                    "isim": isim,
                    "cid": str(c.cid),
                    "formul": c.molecular_formula or "-",
                    "mw": f"{mw:.2f}",
                    "logp": f"{logp:.2f}",
                    "hbd": str(hbd),
                    "hba": str(hba),
                    "tpsa": f"{tpsa:.1f}",
                    "lipinski": durum,
                    "smiles": c.canonical_smiles or c.isomeric_smiles or "-"
                }
            except Exception:
                time.sleep(1.5 * (deneme + 1))

        return {
            "isim": isim, "cid": "API Hatası", "formul": "-",
            "mw": "-", "logp": "-", "hbd": "-", "hba": "-",
            "tpsa": "-", "lipinski": "Zaman Aşımı", "smiles": "-"
        }


class SdfIndirmeWorker(QObject):
    ilerleme = Signal(int, str)
    bitti = Signal(int, str)

    def __init__(self, uygunlar, hedef_dir):
        super().__init__()
        self.uygunlar = uygunlar
        self.hedef_dir = hedef_dir

    def calistir(self):
        import time
        inen = 0
        toplam = len(self.uygunlar)
        for idx, v in enumerate(self.uygunlar, 1):
            cid = v["cid"]
            temiz_ad = re.sub(r"[^A-Za-z0-9_-]", "_", v["isim"])[:28]
            sdf_yol = os.path.join(self.hedef_dir, f"{temiz_ad}_CID{cid}.sdf")
            yuzde = int((idx / toplam) * 100)
            self.ilerleme.emit(yuzde, f"3D SDF indiriliyor ({idx}/{toplam}): {v['isim']}")
            try:
                url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/SDF?record_type=3d"
                with urllib.request.urlopen(url, timeout=15) as r:
                    veri = r.read().decode("utf-8", errors="replace")
            except Exception:
                try:
                    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/SDF"
                    with urllib.request.urlopen(url, timeout=15) as r:
                        veri = r.read().decode("utf-8", errors="replace")
                except Exception:
                    continue
            with open(sdf_yol, "w", encoding="utf-8") as f:
                f.write(veri)
            inen += 1
            time.sleep(0.25)
        self.bitti.emit(inen, self.hedef_dir)


class TekliDockingWorker(QObject):
    ilerleme = Signal(str)
    bitti = Signal(str, str)

    def __init__(self, reseptor_yol, ligand_yol, dock_klasor, vina_bin, obabel_bin, cx, cy, cz, boyut, exh):
        super().__init__()
        self.reseptor_yol = reseptor_yol
        self.ligand_yol = ligand_yol
        self.dock_klasor = dock_klasor
        self.vina_bin = vina_bin
        self.obabel_bin = obabel_bin
        self.cx = cx
        self.cy = cy
        self.cz = cz
        self.boyut = boyut
        self.exh = exh

    def calistir(self):
        try:
            rec_temiz = os.path.join(self.dock_klasor, "reseptor_temiz.pdb")
            rec_pdbqt = os.path.join(self.dock_klasor, "reseptor.pdbqt")
            lig_pdbqt = os.path.join(self.dock_klasor, "ligand.pdbqt")
            out_pdbqt = os.path.join(self.dock_klasor, "vina_cikti.pdbqt")
            out_pdb = os.path.join(self.dock_klasor, "vina_en_iyi_poz.pdb")
            kompleks_pdb = os.path.join(self.dock_klasor, f"kompleks_{os.path.splitext(os.path.basename(self.ligand_yol))[0]}.pdb")

            with open(self.reseptor_yol, "r", encoding="utf-8", errors="replace") as f_in, open(rec_temiz, "w", encoding="utf-8") as f_out:
                for s in f_in:
                    if s.startswith("ATOM"):
                        f_out.write(s)

            self.ilerleme.emit("1/4 Lipinski 5 Kuralı ve fizikokimyasal özellikler kontrol ediliyor...\n")
            try:
                from rdkit import Chem
                from rdkit.Chem import Descriptors, Lipinski
                mol = Chem.SDMolSupplier(self.ligand_yol)[0] if self.ligand_yol.lower().endswith(".sdf") else Chem.MolFromPDBFile(self.ligand_yol)
                if mol:
                    mw = Descriptors.MolWt(mol)
                    logp = Descriptors.MolLogP(mol)
                    hbd = Lipinski.NumHDonors(mol)
                    hba = Lipinski.NumHAcceptors(mol)
                    ihlal = sum([mw > 500, logp > 5, hbd > 5, hba > 10])
                    durum = "UYGUN (İlaç adayı kriterlerini karşılıyor)" if ihlal <= 1 else f"DİKKAT ({ihlal} kural ihlali)"
                    self.ilerleme.emit(f"   • Mol Ağırlığı: {mw:.1f} Da | LogP: {logp:.2f} | H-Donör: {hbd} | H-Akseptör: {hba} -> {durum}\n")
            except Exception:
                pass

            self.ilerleme.emit("2/4 OpenBabel ile PDBQT formatları ve Gasteiger yükleri hazırlanıyor...")
            _gizli_calistir([self.obabel_bin, rec_temiz, "-p", "7.4", "-xr", "-O", rec_pdbqt], capture_output=True, text=True)
            _gizli_calistir([self.obabel_bin, self.ligand_yol, "-p", "7.4", "-O", lig_pdbqt], capture_output=True, text=True)

            self.ilerleme.emit("3/4 AutoDock Vina moleküler kenetleme simülasyonu çalışıyor (lütfen bekleyin)...")
            cmd = [
                self.vina_bin,
                "--receptor", rec_pdbqt,
                "--ligand", lig_pdbqt,
                "--center_x", self.cx,
                "--center_y", self.cy,
                "--center_z", self.cz,
                "--size_x", self.boyut,
                "--size_y", self.boyut,
                "--size_z", self.boyut,
                "--exhaustiveness", self.exh,
                "--out", out_pdbqt
            ]
            res = _gizli_calistir(cmd, capture_output=True, text=True)
            self.ilerleme.emit("\n4/4 VINA BAĞLANMA ENERJİSİ TABLOSU (kcal/mol):\n" + "-" * 55)
            for satir in res.stdout.splitlines():
                if any(k in satir for k in ("mode", "-----", "   1 ", "   2 ", "   3 ", "   4 ", "   5 ")):
                    self.ilerleme.emit(satir)

            if os.path.exists(out_pdbqt):
                _gizli_calistir([self.obabel_bin, out_pdbqt, "-f", "1", "-l", "1", "-O", out_pdb], capture_output=True, text=True)
                vina_skorlar = []
                try:
                    with open(out_pdbqt, "r", encoding="utf-8", errors="replace") as f_out_q:
                        for vs in f_out_q:
                            if vs.startswith("REMARK VINA RESULT:"):
                                parcalar = vs.replace("REMARK VINA RESULT:", "").split()
                                if len(parcalar) >= 3:
                                    vina_skorlar.append((len(vina_skorlar) + 1, parcalar[0], parcalar[1], parcalar[2]))
                except Exception:
                    pass
                with open(kompleks_pdb, "w", encoding="utf-8") as fk:
                    for mod_no, aff, rmsd_l, rmsd_u in vina_skorlar:
                        fk.write(f"REMARK VINA_POZ {mod_no} {aff} {rmsd_l} {rmsd_u}\n")
                    with open(rec_temiz, "r", encoding="utf-8") as f_rec:
                        for rs in f_rec:
                            if rs.startswith("ATOM"):
                                fk.write(rs)
                    fk.write("TER\n")
                    atom_no = 90001
                    if os.path.exists(out_pdb):
                        with open(out_pdb, "r", encoding="utf-8") as f_lig:
                            for ls in f_lig:
                                if ls.startswith(("ATOM", "HETATM")) and len(ls) >= 54:
                                    atom_ad = ls[12:16].strip() or "C"
                                    atom_ad_fmt = f"{atom_ad:<4}"[:4] if len(atom_ad) == 4 else f" {atom_ad:<3}"[:4]
                                    x_str = ls[30:38]
                                    y_str = ls[38:46]
                                    z_str = ls[46:54]
                                    elem = ls[76:78].strip() if len(ls) >= 78 else "".join(c for c in atom_ad if c.isalpha())[:2]
                                    fk.write(f"HETATM{atom_no:5d} {atom_ad_fmt} LIG Z 999    {x_str}{y_str}{z_str}  1.00  0.00          {elem:>2}\n")
                                    atom_no += 1
                    fk.write("END\n")
                self.bitti.emit(kompleks_pdb, "")
            else:
                self.bitti.emit("", f"Vina çıktısı oluşturulamadı:\n{res.stderr}")
        except Exception as e:
            self.bitti.emit("", str(e))


class MolekulTaramaSekmesi(QWidget):
    def __init__(self, ana_pencere):
        super().__init__()
        self.ana_pencere = ana_pencere
        self.dosya_yolu = None
        self.son_veriler = []
        self._arayuz_kur()

    def _arayuz_kur(self):
        from PySide6.QtWidgets import QTableWidget, QTableWidgetItem, QProgressBar, QHeaderView
        from PySide6.QtGui import QColor
        self.QTableWidgetItem = QTableWidgetItem
        self.QColor = QColor

        duzen = QVBoxLayout(self)
        duzen.setContentsMargins(14, 14, 14, 14)
        duzen.setSpacing(10)

        ust = QHBoxLayout()
        self.btn_dosya = QPushButton("📂 Excel / CSV / TXT Seç")
        self.btn_dosya.clicked.connect(self.dosya_sec)

        self.lbl_durum = QLabel("İlk sütunda bileşik adları veya PubChem CID'leri bulunan bir dosya seçin.")
        self.lbl_durum.setStyleSheet("color: #9ca3af;")

        self.btn_baslat = QPushButton("▶ Taramayı Başlat")
        self.btn_baslat.setObjectName("Primary")
        self.btn_baslat.setEnabled(False)
        self.btn_baslat.clicked.connect(self.taramayi_baslat)

        self.btn_sdf_indir = QPushButton("3D SDF İndir (Uygunlar)")
        self.btn_sdf_indir.setEnabled(False)
        self.btn_sdf_indir.clicked.connect(self.uygun_sdfleri_indir)

        self.btn_excel = QPushButton("Excel'e Aktar (.xlsx)")
        self.btn_excel.setObjectName("Success")
        self.btn_excel.setEnabled(False)
        self.btn_excel.clicked.connect(self.excel_kaydet)

        ust.addWidget(self.btn_dosya)
        ust.addWidget(self.lbl_durum, 1)
        ust.addWidget(self.btn_baslat)
        ust.addWidget(self.btn_sdf_indir)
        ust.addWidget(self.btn_excel)
        duzen.addLayout(ust)

        self.progress = QProgressBar()
        self.progress.setValue(0)
        self.progress.setStyleSheet("QProgressBar { background:#121418; border:1px solid #374151; border-radius:5px; text-align:center; color:#f3f4f6; } QProgressBar::chunk { background:#2563eb; }")
        duzen.addWidget(self.progress)

        self.tablo = QTableWidget()
        self.tablo.setColumnCount(10)
        self.tablo.setHorizontalHeaderLabels([
            "Bileşik Adı", "CID", "Formül", "MW (g/mol)", "XLogP",
            "HBD", "HBA", "TPSA (Å²)", "Lipinski Durumu", "Canonical SMILES"
        ])
        self.tablo.setStyleSheet("QTableWidget { background-color:#111827; color:#f3f4f6; gridline-color:#1f2937; border:1px solid #2e3440; border-radius:6px; } QHeaderView::section { background-color:#1f2937; color:#93c5fd; font-weight:bold; padding:6px; border:none; }")
        self.tablo.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        duzen.addWidget(self.tablo)

    def dosya_sec(self):
        deney_dir = self.ana_pencere._aktif_deney_klasoru()
        os.makedirs(deney_dir, exist_ok=True)
        bulunanlar = []
        for kok, _, dosyalar in os.walk(deney_dir):
            for fn in sorted(dosyalar):
                if fn.lower().endswith((".xlsx", ".xls", ".csv", ".txt")):
                    tam = os.path.join(kok, fn)
                    goreli = os.path.relpath(tam, deney_dir)
                    bulunanlar.append((goreli, tam, os.path.getmtime(tam)))

        bulunanlar.sort(key=lambda x: x[2], reverse=True)

        if not bulunanlar:
            QMessageBox.information(
                self,
                "Deney Dosyası Bulunamadı",
                f"Aktif deney klasöründe ({self.ana_pencere.aktif_deney}) henüz taranabilecek bir Excel, CSV veya TXT dosyası yok.\n\n"
                "Önce GC-MS / PubMed aramasından Excel oluşturabilir veya 'Deney Dosyaları' sekmesinden dosya yükleyebilirsiniz."
            )
            return

        dlg = QDialog(self)
        dlg.setWindowTitle(f"Deney Dosyası Seç — {self.ana_pencere.aktif_deney}")
        dlg.resize(520, 380)
        d_lay = QVBoxLayout(dlg)
        d_lay.setContentsMargins(16, 16, 16, 16)
        d_lay.setSpacing(10)

        lbl = QLabel(f"Aktif deney klasöründeki tablo/liste dosyaları ({len(bulunanlar)} adet):")
        lbl.setStyleSheet("font-weight: bold; color: #93c5fd;")
        d_lay.addWidget(lbl)

        liste = QListWidget()
        for goreli, tam, _ in bulunanlar:
            it = QListWidgetItem(f"📊 {goreli}" if goreli.lower().endswith((".xlsx", ".xls", ".csv")) else f"📄 {goreli}")
            it.setData(Qt.UserRole, tam)
            liste.addItem(it)
        liste.setCurrentRow(0)
        d_lay.addWidget(liste, 1)

        alt = QHBoxLayout()
        alt.addStretch()
        btn_iptal = QPushButton("İptal")
        btn_iptal.clicked.connect(dlg.reject)
        btn_sec = QPushButton("Seç")
        btn_sec.setObjectName("Primary")
        btn_sec.clicked.connect(dlg.accept)
        alt.addWidget(btn_iptal)
        alt.addWidget(btn_sec)
        d_lay.addLayout(alt)

        liste.itemDoubleClicked.connect(lambda _: dlg.accept())

        if dlg.exec() == QDialog.Accepted and liste.currentItem():
            yol = liste.currentItem().data(Qt.UserRole)
            self.dosya_yolu = yol
            self.lbl_durum.setText(f"Seçilen dosya: {os.path.relpath(yol, deney_dir)}")
            self.lbl_durum.setStyleSheet("color: #38bdf8; font-weight: bold;")
            self.btn_baslat.setEnabled(True)

    def taramayi_baslat(self):
        if not self.dosya_yolu:
            return
        self.btn_baslat.setEnabled(False)
        self.btn_dosya.setEnabled(False)
        self.btn_excel.setEnabled(False)
        self.btn_sdf_indir.setEnabled(False)
        self.tablo.setRowCount(0)

        self.worker = MolekulTaramaWorker(self.dosya_yolu)
        self.worker.ilerleme.connect(self._ilerleme_guncelle)
        self.worker.sonuc_hazir.connect(self._tarama_bitti)
        self.worker.hata.connect(self._hata_goster)
        threading.Thread(target=self.worker.calistir, daemon=True).start()

    def _ilerleme_guncelle(self, yuzde, mesaj):
        self.progress.setValue(yuzde)
        self.lbl_durum.setText(mesaj)

    def _tarama_bitti(self, sonuclar):
        self.son_veriler = sonuclar
        self.tablo.setRowCount(len(sonuclar))
        anahtarlar = ["isim", "cid", "formul", "mw", "logp", "hbd", "hba", "tpsa", "lipinski", "smiles"]

        for satir, veri in enumerate(sonuclar):
            for sutun, k in enumerate(anahtarlar):
                hucre = self.QTableWidgetItem(str(veri[k]))
                if k == "lipinski":
                    if "Uygun (" in veri[k]:
                        hucre.setBackground(self.QColor("#065f46"))
                        hucre.setForeground(self.QColor("#d1fae5"))
                    elif "Kabul Edilebilir" in veri[k]:
                        hucre.setBackground(self.QColor("#92400e"))
                        hucre.setForeground(self.QColor("#fef3c7"))
                    elif "Uygun Değil" in veri[k]:
                        hucre.setBackground(self.QColor("#991b1b"))
                        hucre.setForeground(self.QColor("#fee2e2"))
                self.tablo.setItem(satir, sutun, hucre)

        self.lbl_durum.setStyleSheet("color: #34d399; font-weight: bold;")
        self.lbl_durum.setText(f"Tamamlandı: {len(sonuclar)} molekül analiz edildi.")
        self.btn_baslat.setEnabled(True)
        self.btn_dosya.setEnabled(True)
        self.btn_excel.setEnabled(len(sonuclar) > 0)
        self.btn_sdf_indir.setEnabled(len(sonuclar) > 0)

    def _hata_goster(self, mesaj):
        QMessageBox.critical(self, "Tarama Hatası", mesaj)
        self.btn_baslat.setEnabled(True)
        self.btn_dosya.setEnabled(True)

    def excel_kaydet(self):
        if not self.son_veriler:
            return
        import pandas as pd
        varsayilan = os.path.join(self.ana_pencere._aktif_deney_klasoru(), "molekul_lipinski_sonuclari.xlsx")
        yol, _ = QFileDialog.getSaveFileName(self, "Tarama Sonuçlarını Kaydet", varsayilan, "Excel Dosyası (*.xlsx)")
        if yol:
            if not yol.lower().endswith(".xlsx"):
                yol += ".xlsx"
            _excel_guzel_kaydet(pd.DataFrame(self.son_veriler), yol)
            self.ana_pencere.deney_dosyalarini_yenile()
            self.lbl_durum.setStyleSheet("color: #34d399; font-weight: bold;")
            self.lbl_durum.setText(f"Excel kaydedildi ve dahili görüntüleyicide açıldı: {os.path.basename(yol)}")
            self.ana_pencere._excel_penceresi_ac(yol)

    def uygun_sdfleri_indir(self):
        uygunlar = [v for v in self.son_veriler if v["cid"].isdigit() and ("Uygun (" in v["lipinski"] or "Kabul Edilebilir" in v["lipinski"])]
        if not uygunlar:
            QMessageBox.warning(self, "Uygun Bileşik Yok", "Lipinski kriterlerine uyan geçerli CID bulunamadı.")
            return
        hedef_dir = os.path.join(self.ana_pencere._aktif_deney_klasoru(), "3D_Yapilar")
        os.makedirs(hedef_dir, exist_ok=True)
        self.btn_sdf_indir.setEnabled(False)
        self.btn_baslat.setEnabled(False)
        self.progress.setValue(0)
        self.sdf_worker = SdfIndirmeWorker(uygunlar, hedef_dir)
        self.sdf_worker.ilerleme.connect(self._ilerleme_guncelle)
        self.sdf_worker.bitti.connect(self._sdf_indirme_bitti)
        threading.Thread(target=self.sdf_worker.calistir, daemon=True).start()

    def _sdf_indirme_bitti(self, inen, hedef_dir):
        self.btn_sdf_indir.setEnabled(len(self.son_veriler) > 0)
        self.btn_baslat.setEnabled(True)
        self.lbl_durum.setStyleSheet("color: #34d399; font-weight: bold;")
        self.lbl_durum.setText(f"3D SDF indirme tamamlandı: {inen} dosya.")
        self.ana_pencere.deney_dosyalarini_yenile()
        QMessageBox.information(self, "3D SDF İndirme Tamamlandı", f"{inen} adet Lipinski-uygun molekülün 3D SDF yapısı AutoDock Vina için indirildi:\n{hedef_dir}")

class ExcelGoruntuleyiciPencere(QWidget):
    """Harici uygulama (LibreOffice/Excel) gerektirmeden .xlsx/.xls/.csv dosyalarını tablo görünümünde açan dahili pencere."""
    def __init__(self, dosya_yolu, parent=None):
        super().__init__(parent, Qt.Window)
        from PySide6.QtWidgets import QTableWidget, QTableWidgetItem, QHeaderView
        from PySide6.QtGui import QColor
        self.QTableWidget = QTableWidget
        self.QTableWidgetItem = QTableWidgetItem
        self.QHeaderView = QHeaderView
        self.QColor = QColor
        self.dosya_yolu = dosya_yolu
        self.tablolar = []

        self.setAttribute(Qt.WA_DeleteOnClose)
        self.setWindowFlags(
            Qt.Window |
            Qt.WindowMinimizeButtonHint |
            Qt.WindowMaximizeButtonHint |
            Qt.WindowCloseButtonHint
        )
        self.setWindowTitle(f"📊 {os.path.basename(dosya_yolu)} — Dahili Excel Görüntüleyici")
        self.resize(1080, 680)
        self._arayuz_kur()
        self._dosyayi_yukle()

    def _arayuz_kur(self):
        duzen = QVBoxLayout(self)
        duzen.setContentsMargins(14, 14, 14, 14)
        duzen.setSpacing(10)

        ust = QHBoxLayout()
        self.lbl_baslik = QLabel(f"📊 {os.path.basename(self.dosya_yolu)}")
        self.lbl_baslik.setStyleSheet("font-size: 14px; font-weight: bold; color: #38bdf8;")
        ust.addWidget(self.lbl_baslik)

        self.lbl_ozet = QLabel("")
        self.lbl_ozet.setStyleSheet("color: #9ca3af; font-size: 12px; margin-left: 8px;")
        ust.addWidget(self.lbl_ozet)
        ust.addStretch()

        self.ara_edit = QLineEdit()
        self.ara_edit.setPlaceholderText("Tabloda ara / filtrele (bileşik, CID, durum...)")
        self.ara_edit.setFixedWidth(260)
        self.ara_edit.textChanged.connect(self._filtrele)
        ust.addWidget(self.ara_edit)

        btn_kopyala = QPushButton("Tabloyu Kopyala")
        btn_kopyala.clicked.connect(self._tabloyu_kopyala)
        ust.addWidget(btn_kopyala)

        btn_yenile = QPushButton("↻ Yenile")
        btn_yenile.clicked.connect(self._dosyayi_yukle)
        ust.addWidget(btn_yenile)

        btn_kapat = QPushButton("Kapat")
        btn_kapat.setObjectName("Primary")
        btn_kapat.clicked.connect(self.close)
        ust.addWidget(btn_kapat)
        duzen.addLayout(ust)

        self.sayfa_sekmeleri = QTabWidget()
        duzen.addWidget(self.sayfa_sekmeleri, 1)

    def _sayfalari_oku(self):
        ext = os.path.splitext(self.dosya_yolu)[1].lower()
        sayfalar = []
        if ext == ".xlsx":
            import openpyxl
            wb = openpyxl.load_workbook(self.dosya_yolu, data_only=True)
            for ad in wb.sheetnames:
                ws = wb[ad]
                satirlar = [list(r) for r in ws.iter_rows(values_only=True)]
                if satirlar:
                    basliklar = [str(h) if h is not None else f"Sütun {i+1}" for i, h in enumerate(satirlar[0])]
                    veriler = satirlar[1:]
                else:
                    basliklar, veriler = [], []
                sayfalar.append((ad, basliklar, veriler))
            wb.close()
        elif ext == ".csv":
            import pandas as pd
            df = pd.read_csv(self.dosya_yolu)
            sayfalar.append(("CSV", list(df.columns.astype(str)), df.values.tolist()))
        else:
            import pandas as pd
            xls = pd.read_excel(self.dosya_yolu, sheet_name=None)
            for ad, df in xls.items():
                sayfalar.append((str(ad), list(df.columns.astype(str)), df.values.tolist()))
        return sayfalar

    def _dosyayi_yukle(self):
        import pandas as pd
        self.sayfa_sekmeleri.clear()
        self.tablolar.clear()
        try:
            sayfalar = self._sayfalari_oku()
        except Exception as e:
            QMessageBox.critical(self, "Dosya Okuma Hatası", f"Excel/CSV dosyası okunamadı:\n{e}")
            return

        toplam_satir = 0
        toplam_sutun = 0
        for sayfa_ad, basliklar, veriler in sayfalar:
            tablo = self.QTableWidget()
            tablo.setAlternatingRowColors(True)
            tablo.setEditTriggers(self.QTableWidget.NoEditTriggers)
            tablo.setSelectionBehavior(self.QTableWidget.SelectItems)
            tablo.setColumnCount(len(basliklar))
            tablo.setRowCount(len(veriler))
            tablo.setHorizontalHeaderLabels(basliklar)
            tablo.setStyleSheet(
                "QTableWidget { background-color: #111827; alternate-background-color: #161f30; color: #f3f4f6; "
                "gridline-color: #263042; border: 1px solid #2e3440; border-radius: 6px; font-size: 12.5px; } "
                "QHeaderView::section { background-color: #1e3a8a; color: #ffffff; font-weight: bold; padding: 7px; border: 1px solid #2e3440; } "
                "QTableWidget::item:selected { background-color: #2563eb; color: #ffffff; }"
            )

            lipinski_col = next((i for i, h in enumerate(basliklar) if "lipinski" in h.lower()), -1)
            for r_idx, satir in enumerate(veriler):
                for c_idx in range(len(basliklar)):
                    deger = satir[c_idx] if c_idx < len(satir) else ""
                    if deger is None or (isinstance(deger, float) and pd.isna(deger)):
                        metin = ""
                    else:
                        metin = str(deger)
                    hucre = self.QTableWidgetItem(metin)
                    if c_idx == lipinski_col:
                        if "Uygun (0" in metin or "Uygun (1" in metin or "Uygun (" in metin:
                            hucre.setBackground(self.QColor("#065f46"))
                            hucre.setForeground(self.QColor("#d1fae5"))
                        elif "Kabul Edilebilir" in metin:
                            hucre.setBackground(self.QColor("#92400e"))
                            hucre.setForeground(self.QColor("#fef3c7"))
                        elif "Uygun Değil" in metin or "Kabul Edilmez" in metin:
                            hucre.setBackground(self.QColor("#991b1b"))
                            hucre.setForeground(self.QColor("#fee2e2"))
                        elif "Veri Yok" in metin:
                            hucre.setBackground(self.QColor("#374151"))
                            hucre.setForeground(self.QColor("#d1d5db"))
                    tablo.setItem(r_idx, c_idx, hucre)

            tablo.resizeColumnsToContents()
            for c_idx in range(len(basliklar)):
                if tablo.columnWidth(c_idx) > 280:
                    tablo.setColumnWidth(c_idx, 280)
                elif tablo.columnWidth(c_idx) < 75:
                    tablo.setColumnWidth(c_idx, 85)
            tablo.setSortingEnabled(True)
            self.sayfa_sekmeleri.addTab(tablo, f"📄 {sayfa_ad} ({len(veriler)})")
            self.tablolar.append(tablo)
            if not toplam_satir:
                toplam_satir = len(veriler)
                toplam_sutun = len(basliklar)

        self.sayfa_sekmeleri.tabBar().setVisible(len(sayfalar) > 1)
        self.lbl_ozet.setText(f"{toplam_satir} satır • {toplam_sutun} sütun")
        if self.ara_edit.text().strip():
            self._filtrele(self.ara_edit.text())

    def _filtrele(self, metin):
        q = metin.strip().lower()
        idx = self.sayfa_sekmeleri.currentIndex()
        if idx < 0 or idx >= len(self.tablolar):
            return
        tablo = self.tablolar[idx]
        gorunen = 0
        for r in range(tablo.rowCount()):
            if not q:
                eslesti = True
            else:
                eslesti = any(
                    q in (tablo.item(r, c).text().lower() if tablo.item(r, c) else "")
                    for c in range(tablo.columnCount())
                )
            tablo.setRowHidden(r, not eslesti)
            if eslesti:
                gorunen += 1
        self.lbl_ozet.setText(f"{gorunen}/{tablo.rowCount()} satır • {tablo.columnCount()} sütun")

    def _tabloyu_kopyala(self):
        idx = self.sayfa_sekmeleri.currentIndex()
        if idx < 0 or idx >= len(self.tablolar):
            return
        tablo = self.tablolar[idx]
        basliklar = [tablo.horizontalHeaderItem(c).text() if tablo.horizontalHeaderItem(c) else "" for c in range(tablo.columnCount())]
        satirlar = ["\t".join(basliklar)]
        for r in range(tablo.rowCount()):
            if tablo.isRowHidden(r):
                continue
            satirlar.append("\t".join(tablo.item(r, c).text() if tablo.item(r, c) else "" for c in range(tablo.columnCount())))
        QApplication.clipboard().setText("\n".join(satirlar))
        self.lbl_ozet.setText("Görünür tablo panoya kopyalandı!")


class BiyoinformatikApp(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("Biyoinformatik Asistanı")
        self.resize(1240, 800)
        self.ayarlar = ayarlari_yukle()
        self.deney_listesi = deneyleri_yukle()
        self.aktif_deney = self.deney_listesi[0]
        self.deney_oturumlari = {d: {"kayitlar": [], "konu": "", "db": ""} for d in self.deney_listesi}
        self.secili_dosya_yolu = None
        self.kopru = SinyalKopru()
        self.kopru.durum.connect(self._durum_yaz)
        self.kopru.bitti.connect(self._arama_tamamlandi)
        self.kopru.analiz_durum.connect(self._analiz_durum_yaz)
        self.kopru.analiz_bitti.connect(self._analiz_tamamlandi)
        self.kopru.ucboyut_bitti.connect(self._ucboyut_sonuc_goster)
        self.kopru.agac_ciz.connect(self._filogenetik_agac_penceresi_ac)
        self._arayuz_kur()
        os.makedirs(self._aktif_deney_klasoru(), exist_ok=True)
        self.deney_dosyalarini_yenile()

    def _aktif_deney_klasoru(self):
        return os.path.join(os.path.expanduser(self.ayarlar["ana_yol"]), temiz_klasor_adi(self.aktif_deney, "Genel_Deney"))

    def _arayuz_kur(self):
        ana_widget = QWidget()
        self.setCentralWidget(ana_widget)
        ana_duzen = QHBoxLayout(ana_widget)
        ana_duzen.setContentsMargins(0, 0, 0, 0)
        ana_duzen.setSpacing(0)

        self.sidebar = QFrame()
        self.sidebar.setObjectName("Sidebar")
        self.sidebar.setFixedWidth(275)
        sb_duzen = QVBoxLayout(self.sidebar)
        sb_duzen.setContentsMargins(16, 18, 16, 18)
        sb_duzen.setSpacing(10)

        lbl_deney = QLabel("Deney Yönetimi")
        lbl_deney.setStyleSheet("font-size: 17px; font-weight: bold; color: #f9fafb;")
        sb_duzen.addWidget(lbl_deney)

        btn_yeni = QPushButton("+ Yeni Deney Oluştur")
        btn_yeni.setObjectName("Success")
        btn_yeni.clicked.connect(self._yeni_deney_olustur)
        sb_duzen.addWidget(btn_yeni)

        self.deney_list_widget = QListWidget()
        self.deney_list_widget.itemClicked.connect(self._deney_secildi)
        sb_duzen.addWidget(self.deney_list_widget, 1)

        btn_sil_deney = QPushButton("Seçili Deneyi Listeden Kaldır")
        btn_sil_deney.clicked.connect(self._deney_sil)
        sb_duzen.addWidget(btn_sil_deney)

        ana_duzen.addWidget(self.sidebar)

        sag_alan = QWidget()
        self.sag_duzen = QVBoxLayout(sag_alan)
        self.sag_duzen.setContentsMargins(20, 16, 20, 16)
        self.sag_duzen.setSpacing(12)

        self.sag_duzen.setContentsMargins(14, 10, 14, 12)
        self.sag_duzen.setSpacing(8)

        self.ust_baslik_lbl = QLabel("Biyoinformatik Asistanı")
        self.ust_baslik_lbl.setVisible(False)

        self.sekmeler = QTabWidget()
        self.sekmeler.setStyleSheet('''
            QTabWidget::pane {
                border: 1px solid #2e3440;
                border-radius: 8px;
                background-color: #181a1f;
                top: -1px;
            }
            QTabBar::tab {
                background-color: #21252e;
                color: #9ca3af;
                padding: 8px 14px;
                border-top-left-radius: 6px;
                border-top-right-radius: 6px;
                margin-right: 3px;
                font-weight: 600;
                font-size: 12.5px;
            }
            QTabBar::tab:selected {
                background-color: #2563eb;
                color: #ffffff;
            }
            QTabBar::tab:hover:!selected {
                background-color: #2d333f;
                color: #f3f4f6;
            }
        ''')

        self.sag_kose_widget = QWidget()
        kose_duzen = QHBoxLayout(self.sag_kose_widget)
        kose_duzen.setContentsMargins(0, 0, 0, 4)
        kose_duzen.setSpacing(6)

        self.aktif_rozet = QLabel(f"Aktif: {self.aktif_deney}")
        self.aktif_rozet.setStyleSheet(
            "background-color: #1e3a8a; color: #dbeafe; padding: 5px 11px; "
            "border-radius: 6px; font-weight: bold; font-size: 12px;"
        )
        kose_duzen.addWidget(self.aktif_rozet)

        self.ayar_btn = QPushButton("⚙ Ayarlar")
        self.ayar_btn.setStyleSheet("padding: 5px 11px; font-size: 12px;")
        self.ayar_btn.clicked.connect(self._ayarlari_ac)
        kose_duzen.addWidget(self.ayar_btn)

        self.sekmeler.setCornerWidget(self.sag_kose_widget, Qt.TopRightCorner)
        self.sag_duzen.addWidget(self.sekmeler)

        tab1 = QWidget()
        t1_duzen = QVBoxLayout(tab1)
        arama_bar = QHBoxLayout()
        self.term_edit = QLineEdit()
        self.term_edit.setPlaceholderText("Örn: insan mitokondriyal dnası, e coli 16s rrna, reca protein...")
        self.term_edit.returnPressed.connect(self.aramayi_baslat)
        arama_bar.addWidget(self.term_edit, 1)

        self.kayit_lbl = QLabel("Kayıt: 3")
        arama_bar.addWidget(self.kayit_lbl)
        self.kayit_slider = QSlider(Qt.Horizontal)
        self.kayit_slider.setRange(1, 15)
        self.kayit_slider.setValue(3)
        self.kayit_slider.setFixedWidth(120)
        self.kayit_slider.valueChanged.connect(lambda v: self.kayit_lbl.setText(f"Kayıt: {v}"))
        arama_bar.addWidget(self.kayit_slider)

        self.ara_btn = QPushButton("Ara ve Getir")
        self.ara_btn.setObjectName("Primary")
        self.ara_btn.clicked.connect(self.aramayi_baslat)
        arama_bar.addWidget(self.ara_btn)
        t1_duzen.addLayout(arama_bar)

        self.durum_lbl = QLabel("")
        self._varsayilan_durum_yaz()
        t1_duzen.addWidget(self.durum_lbl)

        self.scroll = QScrollArea()
        self.scroll.setWidgetResizable(True)
        self.sonuc_kapsayici = QWidget()
        self.sonuc_duzen = QVBoxLayout(self.sonuc_kapsayici)
        self.sonuc_duzen.setAlignment(Qt.AlignTop)
        self.scroll.setWidget(self.sonuc_kapsayici)
        t1_duzen.addWidget(self.scroll)
        self.sekmeler.addTab(tab1, "Veritabanı & İndirme")

        tab2 = QWidget()
        t2_duzen = QVBoxLayout(tab2)
        dosya_ust = QHBoxLayout()
        self.klasor_yol_lbl = QLabel("")
        self.klasor_yol_lbl.setStyleSheet("color: #4ade80; font-weight: bold;")
        dosya_ust.addWidget(self.klasor_yol_lbl)
        dosya_ust.addStretch()
        btn_yenile = QPushButton("Listeyi Yenile")
        btn_yenile.clicked.connect(self.deney_dosyalarini_yenile)
        dosya_ust.addWidget(btn_yenile)
        btn_ac = QPushButton("Klasörü Sistemde Aç")
        btn_ac.clicked.connect(lambda: _sistemde_ac(self._aktif_deney_klasoru()))
        dosya_ust.addWidget(btn_ac)
        t2_duzen.addLayout(dosya_ust)

        self.dosya_ad_btn = QPushButton("Yeniden Adlandır")
        self.dosya_ad_btn.setEnabled(False)
        self.dosya_ad_btn.clicked.connect(self._secili_dosyayi_yeniden_adlandir)
        dosya_ust.addWidget(self.dosya_ad_btn)

        self.dosya_sil_btn = QPushButton("Dosyayı Sil")
        self.dosya_sil_btn.setObjectName("Danger")
        self.dosya_sil_btn.setEnabled(False)
        self.dosya_sil_btn.clicked.connect(self._secili_dosyayi_sil)
        dosya_ust.addWidget(self.dosya_sil_btn)

        self.dosya_listesi = QTreeWidget()
        self.dosya_listesi.setHeaderHidden(True)
        self.dosya_listesi.setAnimated(True)
        self.dosya_listesi.setIndentation(22)
        self.dosya_listesi.setIconSize(QSize(18, 18))
        self.dosya_listesi.setStyleSheet('''
            QTreeWidget {
                font-size: 14px;
                background-color: #111827;
                color: #f3f4f6;
                border: 1px solid #1f2937;
                border-radius: 8px;
                padding: 8px;
            }
            QTreeWidget::item {
                padding: 8px 6px;
                margin: 2px 0px;
                border-radius: 6px;
            }
            QTreeWidget::item:hover {
                background-color: #1f2937;
            }
            QTreeWidget::item:selected {
                background-color: #2563eb;
                color: #ffffff;
            }
        ''')
        self.dosya_listesi.itemClicked.connect(self._dosya_secildi)
        self.dosya_listesi.itemDoubleClicked.connect(self._dosya_cift_tiklandi)
        self.dosya_listesi.setContextMenuPolicy(Qt.CustomContextMenu)
        self.dosya_listesi.customContextMenuRequested.connect(self._dosya_agaci_sag_tik)
        t2_duzen.addWidget(self.dosya_listesi)

        # Deney Dosyalari sekmesine kendi dosya yukleme ve 3D sahneye gonderme cubugu
        bar_kendi = QHBoxLayout()
        btn_yukle_t2 = QPushButton("+ Bilgisayardan Dosya Yükle (PDB / SDF / FASTA / CSV)")
        btn_yukle_t2.setStyleSheet("background-color: #10b981; color: #052e16; font-weight: bold; padding: 6px 12px; border-radius: 6px;")
        btn_3d_t2 = QPushButton("Seçili Yapıyı 3D Sahnede Aç →")
        btn_3d_t2.setStyleSheet("background-color: #3b82f6; color: #ffffff; font-weight: bold; padding: 6px 12px; border-radius: 6px;")
        bar_kendi.addWidget(btn_yukle_t2)
        bar_kendi.addWidget(btn_3d_t2)
        bar_kendi.addStretch()
        t2_duzen.insertLayout(0, bar_kendi)

        btn_yukle_t2.clicked.connect(self._tab2_dosya_yukle)
        btn_3d_t2.clicked.connect(self._tab2_secili_3d_ac)
        self.sekmeler.addTab(tab2, "Deney Dosyaları")

        tab3 = QWidget()
        t3_duzen = QVBoxLayout(tab3)

        ust_analiz = QHBoxLayout()
        ust_analiz.addWidget(QLabel("1. Hedef Dosya:"))
        self.analiz_dosya1 = QComboBox()
        self.analiz_dosya1.setMinimumWidth(240)
        ust_analiz.addWidget(self.analiz_dosya1)

        ust_analiz.addWidget(QLabel("Araç:"))
        self.analiz_arac = QComboBox()
        self.analiz_arac.addItems([
            "Yerel Hızlı BLAST (Aktif Deney Arşivine Karşı)",
            "Yerel İkili BLAST (2 Seçili Dosya Arası)",
            "NCBI Çevrimiçi BLAST (blastn / blastp)",
            "İkili Global Hizalama (Tam Uzunluk Karşılaştırma)",
            "ORF ve Protein Çevirisi (6 Okuma Çerçevesi)",
            "Ters Tamamlayıcı (Reverse Complement) & İstatistik",
            "Filogenetik Ağaç Oluşturucu (Aktif Deneydeki Tüm Türler)",
            "Mutasyon Etki Analizi (Kodon & Amino Asit Değişimi)"
        ])
        self.analiz_arac.currentIndexChanged.connect(self._analiz_arac_degisti)
        ust_analiz.addWidget(self.analiz_arac)

        self.analiz_dosya2_lbl = QLabel("2. Karşılaştırma Dosyası:")
        self.analiz_dosya2 = QComboBox()
        self.analiz_dosya2.setMinimumWidth(220)
        self.analiz_dosya2_lbl.setVisible(False)
        self.analiz_dosya2.setVisible(False)
        ust_analiz.addWidget(self.analiz_dosya2_lbl)
        ust_analiz.addWidget(self.analiz_dosya2)

        self.analiz_calistir_btn = QPushButton("Analizi Başlat")
        self.analiz_calistir_btn.setObjectName("Primary")
        self.analiz_calistir_btn.clicked.connect(self._analizi_baslat)
        ust_analiz.addWidget(self.analiz_calistir_btn)
        ust_analiz.addStretch()
        t3_duzen.addLayout(ust_analiz)

        self.analiz_durum_lbl = QLabel("Aktif deney klasöründeki FASTA dosyalarını seçip analiz başlatabilirsiniz.")
        self.analiz_durum_lbl.setStyleSheet("color: #9ca3af;")
        t3_duzen.addWidget(self.analiz_durum_lbl)

        self.analiz_sonuc_edit = QTextEdit()
        self.analiz_sonuc_edit.setReadOnly(True)
        self.analiz_sonuc_edit.setFont(_mono_font(12))
        t3_duzen.addWidget(self.analiz_sonuc_edit)

        alt_analiz = QHBoxLayout()
        alt_analiz.addStretch()
        self.analiz_kaydet_btn = QPushButton("Sonucu Deney Klasörüne Rapor Olarak Kaydet")
        self.analiz_kaydet_btn.clicked.connect(self._analiz_raporu_kaydet)
        alt_analiz.addWidget(self.analiz_kaydet_btn)
        t3_duzen.addLayout(alt_analiz)

        self.sekmeler.addTab(tab3, "Analiz & BLAST")

        # === 4. SEKME: 3D PROTEİN YAPISI VE PUBCHEM LİGAND İSTASYONU ===
        tab4 = QWidget()
        self.t4_duzen = QVBoxLayout(tab4)
        self.t4_duzen.setSpacing(10)

        ust_3d = QHBoxLayout()
        ust_3d.addWidget(QLabel("Kaynak:"))
        self.ucboyut_kaynak = QComboBox()
        self.ucboyut_kaynak.setMaximumWidth(230)
        self.ucboyut_kaynak.addItems([
            "RCSB PDB (Deneysel 3D Protein)",
            "AlphaFold DB (Yapay Zeka 3D Tahmini - UniProt ID)",
            "PubChem (3D Ligand & Lipinski)"
        ])
        self.ucboyut_kaynak.currentIndexChanged.connect(self._ucboyut_kaynak_degisti)
        ust_3d.addWidget(self.ucboyut_kaynak)

        self.ucboyut_girdi = QLineEdit()
        self.ucboyut_girdi.setMinimumWidth(260)
        self.ucboyut_girdi.setPlaceholderText("Örn: 3S98, 1E3G, 6LU7 veya Insulin...")
        self.ucboyut_girdi.returnPressed.connect(self._ucboyut_baslat)
        ust_3d.addWidget(self.ucboyut_girdi, 2)

        ust_3d.addWidget(QLabel("Stil:"))
        self.ucboyut_stil = QComboBox()
        self.ucboyut_stil.setMaximumWidth(210)
        self.ucboyut_stil.addItems([
            "Karikatür (Cartoon)",
            "Atomik Çubuk (Stick)",
            "Yüzey + Karikatür"
        ])
        ust_3d.addWidget(self.ucboyut_stil)

        self.ucboyut_btn = QPushButton("3D Yapıyı Getir")
        self.ucboyut_btn.setObjectName("Primary")
        self.ucboyut_btn.clicked.connect(self._ucboyut_baslat)
        ust_3d.addWidget(self.ucboyut_btn)
        self.t4_duzen.addLayout(ust_3d)

        self.ucboyut_durum = QLabel("RCSB PDB veya PubChem üzerinden 3B yapı çekip doğrudan uygulama içinde inceleyebilirsiniz.")
        self.ucboyut_durum.setStyleSheet("color: #9ca3af;")
        self.t4_duzen.addWidget(self.ucboyut_durum)

        bolucu_3d = QSplitter(Qt.Horizontal)

        self.ucboyut_rapor = QTextEdit()
        self.ucboyut_rapor.setReadOnly(True)
        self.ucboyut_rapor.setFont(_mono_font(11))
        self.ucboyut_rapor.setMinimumWidth(290)
        self.ucboyut_rapor.setMaximumWidth(350)
        bolucu_3d.addWidget(self.ucboyut_rapor)

        if WEBENGINE_VAR:
            self.ucboyut_tuval = QWebEngineView()
            self.ucboyut_tuval.setPage(LogWebPage(self.ucboyut_tuval))
            self._3d_genis_mod = False
            self.ucboyut_tuval.titleChanged.connect(self._3d_baslik_sinyali_yakala)
            self.ucboyut_tuval.setHtml("<body style='background:#0b1120;color:#64748b;display:flex;align-items:center;justify-content:center;height:100vh;margin:0;font-family:sans-serif;'>3D Molekül Sahnesi Hazır — Yukarıdan bir PDB ID veya bileşik adı aratın</body>")
        else:
            from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
            from matplotlib.figure import Figure
            self.ucboyut_fig = Figure(figsize=(6, 5), dpi=100, facecolor="#0b1120")
            self.ucboyut_ax = self.ucboyut_fig.add_subplot(111, projection="3d")
            self.ucboyut_ax.set_facecolor("#0b1120")
            self.ucboyut_ax.axis("off")
            self.ucboyut_tuval = FigureCanvas(self.ucboyut_fig)

        bolucu_3d.addWidget(self.ucboyut_tuval)
        bolucu_3d.setSizes([310, 890])
        self.t4_duzen.addWidget(bolucu_3d, 1)

        self.son_3d_html_yolu = ""
        self.sekmeler.addTab(tab4, "3D Yapı & PubChem")

        # SEKME 5: MOLEKÜLER DOCKING (AUTODOCK VINA) & LIPINSKI
        tab5 = QWidget()
        t5_lay = QVBoxLayout(tab5)
        t5_lay.setContentsMargins(14, 14, 14, 14)
        t5_lay.setSpacing(10)

        ust_bar5 = QHBoxLayout()

        lbl_r = QLabel("1. Reseptör (Deney Proteinleri):")
        lbl_r.setStyleSheet("color: #93c5fd; font-weight: bold; font-size: 11.5px;")
        self.cmb_dock_reseptor = QComboBox()
        self.cmb_dock_reseptor.setMinimumWidth(210)
        self.cmb_dock_reseptor.setStyleSheet("background-color: #111318; color: #f8fafc; border: 1px solid #334155; border-radius: 5px; padding: 5px;")
        btn_rec_gozat = QPushButton("...")
        btn_rec_gozat.setToolTip("Bilgisayardan başka bir PDB seç")
        btn_rec_gozat.setFixedWidth(30)
        btn_rec_gozat.setStyleSheet("background-color: #2e3440; color: #eceff4; font-weight: bold; padding: 5px; border-radius: 5px;")

        lbl_l = QLabel("2. Ligand (Deney Molekülleri):")
        lbl_l.setStyleSheet("color: #6ee7b7; font-weight: bold; font-size: 11.5px;")
        self.cmb_dock_ligand = QComboBox()
        self.cmb_dock_ligand.setMinimumWidth(200)
        self.cmb_dock_ligand.setStyleSheet("background-color: #111318; color: #f8fafc; border: 1px solid #334155; border-radius: 5px; padding: 5px;")
        btn_lig_gozat = QPushButton("...")
        btn_lig_gozat.setToolTip("Bilgisayardan başka bir SDF/PDB seç")
        btn_lig_gozat.setFixedWidth(30)
        btn_lig_gozat.setStyleSheet("background-color: #2e3440; color: #eceff4; font-weight: bold; padding: 5px; border-radius: 5px;")

        btn_dock_yenile = QPushButton("↻")
        btn_dock_yenile.setToolTip("Deney klasöründeki protein ve ligandları yeniden tara")
        btn_dock_yenile.setFixedWidth(32)
        btn_dock_yenile.setStyleSheet("background-color: #1e293b; color: #38bdf8; font-weight: bold; padding: 5px; border-radius: 5px;")

        btn_oto_kutu = QPushButton("Aktif Cep Merkezini Bul")
        btn_oto_kutu.setStyleSheet("background-color: #0284c7; color: #ffffff; font-weight: bold; padding: 6px 11px; border-radius: 6px;")

        ust_bar5.addWidget(lbl_r)
        ust_bar5.addWidget(self.cmb_dock_reseptor)
        ust_bar5.addWidget(btn_rec_gozat)
        ust_bar5.addSpacing(8)
        ust_bar5.addWidget(lbl_l)
        ust_bar5.addWidget(self.cmb_dock_ligand)
        ust_bar5.addWidget(btn_lig_gozat)
        ust_bar5.addWidget(btn_dock_yenile)
        ust_bar5.addStretch()
        ust_bar5.addWidget(btn_oto_kutu)
        t5_lay.addLayout(ust_bar5)

        kutu_bar = QHBoxLayout()
        self.inp_cx = QLineEdit("0.0"); self.inp_cx.setPlaceholderText("Merkez X")
        self.inp_cy = QLineEdit("0.0"); self.inp_cy.setPlaceholderText("Merkez Y")
        self.inp_cz = QLineEdit("0.0"); self.inp_cz.setPlaceholderText("Merkez Z")
        self.inp_boyut = QLineEdit("22"); self.inp_boyut.setPlaceholderText("Kutu Boyutu (Å)")
        self.inp_exh = QLineEdit("8"); self.inp_exh.setPlaceholderText("Exhaustiveness")

        for etiket, w in [("Merkez X:", self.inp_cx), ("Y:", self.inp_cy), ("Z:", self.inp_cz), ("Kutu (Å):", self.inp_boyut), ("Hassasiyet:", self.inp_exh)]:
            lbl = QLabel(etiket)
            lbl.setStyleSheet("color: #cbd5e1; font-size: 11px;")
            w.setFixedWidth(68)
            w.setStyleSheet("background-color: #111318; color: #f8fafc; border: 1px solid #334155; border-radius: 4px; padding: 4px;")
            kutu_bar.addWidget(lbl)
            kutu_bar.addWidget(w)

        self.btn_vina_baslat = QPushButton("▶ Tekli Başlat")
        self.btn_vina_baslat.setStyleSheet("background-color: #10b981; color: #052e16; font-weight: bold; padding: 7px 13px; border-radius: 6px;")
        self.btn_batch_vina = QPushButton("⚡ Tüm Ligandları Tara (Batch)")
        self.btn_batch_vina.setStyleSheet("background-color: #f59e0b; color: #1f1300; font-weight: bold; padding: 7px 13px; border-radius: 6px;")
        btn_dock_3d = QPushButton("En İyi Pozu 3D Sahnede Aç →")
        btn_dock_3d.setStyleSheet("background-color: #8b5cf6; color: #ffffff; font-weight: bold; padding: 7px 14px; border-radius: 6px;")

        kutu_bar.addStretch()
        kutu_bar.addWidget(self.btn_vina_baslat)
        kutu_bar.addWidget(self.btn_batch_vina)
        kutu_bar.addWidget(btn_dock_3d)
        t5_lay.addLayout(kutu_bar)

        self.dock_cikti = QTextEdit()
        self.dock_cikti.setReadOnly(True)
        self.dock_cikti.setPlaceholderText("Aktif deneyde indirdiğiniz proteinler ve ligandlar yukarıdaki menülere otomatik yüklenir.\nSeçiminizi yapıp 'AutoDock Vina Başlat' butonuna basın...")
        self.dock_cikti.setStyleSheet("background-color: #0d1017; color: #e2e8f0; border: 1px solid #2e3440; border-radius: 6px; padding: 10px; font-family: 'Consolas', 'Ubuntu Mono', monospace; font-size: 12px;")
        t5_lay.addWidget(self.dock_cikti)

        self._secili_reseptor = None
        self._secili_ligand = None
        self._son_kompleks_pdb = None

        self.cmb_dock_reseptor.currentIndexChanged.connect(self._dock_combo_reseptor_degisti)
        self.cmb_dock_ligand.currentIndexChanged.connect(self._dock_combo_ligand_degisti)
        btn_rec_gozat.clicked.connect(self._dock_reseptor_sec)
        btn_lig_gozat.clicked.connect(self._dock_ligand_sec)
        btn_dock_yenile.clicked.connect(self._dock_deney_dosyalarini_tara)
        btn_oto_kutu.clicked.connect(self._dock_aktif_cep_bul)
        self.btn_vina_baslat.clicked.connect(self._dock_vina_calistir)
        self.btn_batch_vina.clicked.connect(self._dock_toplu_calistir)
        btn_dock_3d.clicked.connect(self._dock_sonuc_3d_ac)
        self.sekmeler.addTab(tab5, "Docking (Vina)")
        self.sekme_molekul_tarama = MolekulTaramaSekmesi(self)
        self.sekmeler.addTab(self.sekme_molekul_tarama, "Molekül Tarama")

        self.sekmeler.currentChanged.connect(lambda idx: self._dock_deney_dosyalarini_tara() if idx == 4 else None)
        self._dock_deney_dosyalarini_tara()


        ana_duzen.addWidget(sag_alan, 1)
        self._deney_listesini_doldur()

    def _varsayilan_durum_yaz(self):
        self._durum_yaz(f"Aktif Kaynak: {self.ayarlar['veritabani']}  |  Model: {self.ayarlar['model']}", "#9ca3af")

    def _ayarlari_ac(self):
        pencere = AyarlarPenceresi(self.ayarlar, self)
        if pencere.exec() == QDialog.Accepted:
            self.ayarlar = pencere.ayarlar
            ayarlari_kaydet(self.ayarlar)
            self._varsayilan_durum_yaz()
            self.deney_dosyalarini_yenile()
            self._sonuclari_ciz()

    def _deney_listesini_doldur(self):
        self.deney_list_widget.clear()
        for d in self.deney_listesi:
            item = QListWidgetItem(d)
            self.deney_list_widget.addItem(item)
            if d == self.aktif_deney:
                self.deney_list_widget.setCurrentItem(item)

    def _yeni_deney_olustur(self):
        ad, ok = QInputDialog.getText(self, "Yeni Deney", "Yeni deneyiniz için bir isim girin:")
        if ok and ad.strip():
            temiz = ad.strip()
            if temiz not in self.deney_listesi:
                self.deney_listesi.insert(0, temiz)
                self.deney_oturumlari[temiz] = {"kayitlar": [], "konu": "", "db": ""}
                deneyleri_kaydet(self.deney_listesi)
            self.aktif_deney = temiz
            self._deney_listesini_doldur()
            self._aktif_deney_degisti()

    def _deney_secildi(self, item):
        self.aktif_deney = item.text()
        self._aktif_deney_degisti()

    def _deney_sil(self, *args):
        klasor = self._aktif_deney_klasoru()
        ad = self.aktif_deney

        if len(self.deney_listesi) <= 1:
            QMessageBox.warning(self, "Uyarı", "En az bir aktif çalışma alanı kalmalıdır.")
            return

        kutu = QMessageBox(self)
        kutu.setWindowTitle("Çalışma Alanını Sil")
        kutu.setIcon(QMessageBox.Warning)
        kutu.setText(f"'{ad}' çalışma alanını silmek üzeresiniz.")
        kutu.setInformativeText(f"Bu deneye ait diskteki tüm indirilmiş FASTA dosyaları ve raporlar da kalıcı olarak silinsin mi?\n\nKonum: {klasor}")

        btn_hepsi = kutu.addButton("Evet, Dosyalarla Birlikte Sil", QMessageBox.DestructiveRole)
        btn_liste = kutu.addButton("Sadece Listeden Kaldır", QMessageBox.AcceptRole)
        btn_iptal = kutu.addButton("İptal", QMessageBox.RejectRole)
        kutu.setDefaultButton(btn_iptal)
        kutu.exec()

        tiklanan = kutu.clickedButton()
        if tiklanan == btn_iptal:
            return

        if tiklanan == btn_hepsi and os.path.exists(klasor):
            shutil.rmtree(klasor, ignore_errors=True)

        if ad in self.deney_listesi:
            self.deney_listesi.remove(ad)
        if hasattr(self, "deney_oturumlari") and ad in self.deney_oturumlari:
            del self.deney_oturumlari[ad]

        # Senin kendi kalici kaydetme ve arayuz yenileme fonksiyonlarin:
        deneyleri_kaydet(self.deney_listesi)
        self.aktif_deney = self.deney_listesi[0]
        self._deney_listesini_doldur()
        self._aktif_deney_degisti()

    def _aktif_deney_degisti(self):
        self.aktif_rozet.setText(f"Aktif: {self.aktif_deney}")
        os.makedirs(self._aktif_deney_klasoru(), exist_ok=True)
        self.deney_dosyalarini_yenile()
        self._sonuclari_ciz()

    def _bos_klasorleri_temizle(self, kok_dizin):
        for kok, dizinler, dosyalar in os.walk(kok_dizin, topdown=False):
            if os.path.abspath(kok) == os.path.abspath(kok_dizin):
                continue
            try:
                if not os.listdir(kok):
                    os.rmdir(kok)
            except OSError:
                pass

    def deney_dosyalarini_yenile(self):
        self.dosya_listesi.clear()
        self.secili_dosya_yolu = None
        self.dosya_sil_btn.setText("Dosyayı Sil")
        self.dosya_sil_btn.setEnabled(False)
        if hasattr(self, "dosya_ad_btn"):
            self.dosya_ad_btn.setEnabled(False)

        dizin = self._aktif_deney_klasoru()
        os.makedirs(dizin, exist_ok=True)
        self._bos_klasorleri_temizle(dizin)

        if hasattr(self, "analiz_dosya1"):
            self.analiz_dosya1.clear()
            self.analiz_dosya2.clear()

        kok_item = QTreeWidgetItem([f"📁 {os.path.basename(dizin)}"])
        kok_item.setData(0, Qt.UserRole, dizin)
        self.dosya_listesi.addTopLevelItem(kok_item)

        dugumler = {os.path.abspath(dizin): kok_item}
        sayac = 0

        for kok, dizinler, dosyalar in os.walk(dizin):
            dizinler.sort()
            dosyalar.sort()
            ust_dugum = dugumler.get(os.path.abspath(kok), kok_item)

            for d in dizinler:
                tam_d = os.path.join(kok, d)
                d_item = QTreeWidgetItem([f"📁 {d}"])
                d_item.setData(0, Qt.UserRole, tam_d)
                ust_dugum.addChild(d_item)
                dugumler[os.path.abspath(tam_d)] = d_item

            for f in dosyalar:
                tam_f = os.path.join(kok, f)
                ikon = "📊" if f.lower().endswith((".xlsx", ".xls", ".csv")) else "📄"
                f_item = QTreeWidgetItem([f"{ikon} {f}"])
                f_item.setData(0, Qt.UserRole, tam_f)
                ust_dugum.addChild(f_item)
                sayac += 1

                if hasattr(self, "analiz_dosya1") and f.lower().endswith((".fasta", ".fa", ".fna", ".faa")):
                    goreli = os.path.relpath(tam_f, dizin)
                    self.analiz_dosya1.addItem(goreli, tam_f)
                    self.analiz_dosya2.addItem(goreli, tam_f)

        kok_item.setExpanded(True)
        self.klasor_yol_lbl.setText(f"Klasör: {dizin}  ({sayac} dosya)")

    def _dosya_secildi(self, item, column=0):
        tam = item.data(0, Qt.UserRole)
        if not tam or not os.path.exists(tam):
            return
        self.secili_dosya_yolu = tam
        ana_dizin = os.path.abspath(self._aktif_deney_klasoru())

        if os.path.abspath(tam) == ana_dizin:
            self.dosya_sil_btn.setEnabled(False)
            self.dosya_ad_btn.setEnabled(False)
            self.dosya_sil_btn.setText("Dosyayı Sil")
            return

        self.dosya_sil_btn.setEnabled(True)
        self.dosya_ad_btn.setEnabled(True)
        self.dosya_sil_btn.setText("Klasörü Sil" if os.path.isdir(tam) else "Dosyayı Sil")

    def _dosya_cift_tiklandi(self, item, column=0):
        tam = item.data(0, Qt.UserRole)
        if not tam or not os.path.exists(tam) or os.path.isdir(tam):
            return
        self._dosya_icerik_penceresi_ac(tam)

    def _excel_penceresi_ac(self, tam_yol):
        if not tam_yol or not os.path.exists(tam_yol):
            return
        pencere = ExcelGoruntuleyiciPencere(tam_yol, self)
        if not hasattr(self, "_acik_dosya_pencereleri"):
            self._acik_dosya_pencereleri = []
        self._acik_dosya_pencereleri.append(pencere)
        pencere.destroyed.connect(
            lambda _, p=pencere: self._acik_dosya_pencereleri.remove(p) if p in self._acik_dosya_pencereleri else None
        )
        pencere.show()

    def _dosya_icerik_penceresi_ac(self, tam_yol):
        if str(tam_yol).lower().endswith((".xlsx", ".xls", ".csv")):
            self._excel_penceresi_ac(tam_yol)
            return
        ana_dizin = os.path.abspath(self._aktif_deney_klasoru())
        goreli_ad = os.path.relpath(tam_yol, ana_dizin)
        with open(tam_yol, "r", encoding="utf-8", errors="replace") as f:
            icerik = f.read()

        ek = ""
        if icerik.startswith(">"):
            saf = "".join(icerik.splitlines()[1:]).upper()
            if saf and set(saf).issubset(set("ATCGUN")):
                gc = ((saf.count("G") + saf.count("C")) / len(saf)) * 100
                ek = f"  |  {len(saf):,} bp  |  GC: %{gc:.2f}"
            elif saf:
                ek = f"  |  {len(saf):,} aa"

        pencere = QWidget(self, Qt.Window)
        pencere.setAttribute(Qt.WA_DeleteOnClose)
        pencere.setWindowFlags(
            Qt.Window |
            Qt.WindowMinimizeButtonHint |
            Qt.WindowMaximizeButtonHint |
            Qt.WindowCloseButtonHint
        )
        pencere.setWindowTitle(f"{os.path.basename(tam_yol)} — Dosya İnceleme")
        pencere.resize(880, 640)
        p_duzen = QVBoxLayout(pencere)
        p_duzen.setContentsMargins(16, 16, 16, 16)
        p_duzen.setSpacing(10)

        ust = QHBoxLayout()
        lbl_baslik = QLabel(f"{goreli_ad}{ek}")
        lbl_baslik.setStyleSheet("font-size: 14px; font-weight: bold; color: #38bdf8;")
        ust.addWidget(lbl_baslik)
        ust.addStretch()

        btn_kopyala = QPushButton("Tümünü Kopyala")
        btn_kopyala.clicked.connect(lambda: QApplication.clipboard().setText(icerik))
        ust.addWidget(btn_kopyala)

        btn_kapat = QPushButton("Kapat")
        btn_kapat.setObjectName("Primary")
        btn_kapat.clicked.connect(pencere.close)
        ust.addWidget(btn_kapat)
        p_duzen.addLayout(ust)

        metin_alani = QTextEdit()
        metin_alani.setReadOnly(True)
        metin_alani.setFont(_mono_font(12))
        metin_alani.setPlainText(icerik)
        p_duzen.addWidget(metin_alani)

        if not hasattr(self, "_acik_dosya_pencereleri"):
            self._acik_dosya_pencereleri = []
        self._acik_dosya_pencereleri.append(pencere)
        pencere.destroyed.connect(lambda _, p=pencere: self._acik_dosya_pencereleri.remove(p) if p in self._acik_dosya_pencereleri else None)
        pencere.show()

    def _dosya_agaci_sag_tik(self, pos):
        from PySide6.QtWidgets import QMenu
        item = self.dosya_listesi.itemAt(pos)
        if not item:
            return
        self.dosya_listesi.setCurrentItem(item)
        self._dosya_secildi(item, 0)
        tam = item.data(0, Qt.UserRole)
        ana_dizin = os.path.abspath(self._aktif_deney_klasoru())
        if not tam or os.path.abspath(tam) == ana_dizin:
            return
        menu = QMenu(self)
        act_ac = None
        if not os.path.isdir(tam):
            act_ac = menu.addAction("İçeriği Yeni Pencerede Aç")
        act_ad = menu.addAction("Yeniden Adlandır")
        act_sil = menu.addAction("Sil")
        secilen = menu.exec(self.dosya_listesi.viewport().mapToGlobal(pos))
        if act_ac and secilen == act_ac:
            self._dosya_cift_tiklandi(item, 0)
        elif secilen == act_ad:
            self._secili_dosyayi_yeniden_adlandir()
        elif secilen == act_sil:
            self._secili_dosyayi_sil()

    def _secili_dosyayi_yeniden_adlandir(self):
        if not self.secili_dosya_yolu or not os.path.exists(self.secili_dosya_yolu):
            return
        ana_dizin = os.path.abspath(self._aktif_deney_klasoru())
        hedef = os.path.abspath(self.secili_dosya_yolu)
        if hedef == ana_dizin:
            return
        eski_ad = os.path.basename(hedef)
        klasor_mu = os.path.isdir(hedef)
        kok_ad, uzanti = (eski_ad, "") if klasor_mu else os.path.splitext(eski_ad)
        yeni_kok, ok = QInputDialog.getText(
            self,
            "Klasörü Yeniden Adlandır" if klasor_mu else "Dosyayı Yeniden Adlandır",
            f"Yeni ad ({'uzantı korunur: ' + uzanti if uzanti else 'klasör adı'}):",
            text=kok_ad
        )
        if not ok or not yeni_kok.strip():
            return
        temiz_ad = re.sub(r'[\\/:*?"<>|]', "_", yeni_kok.strip())
        if not klasor_mu and uzanti and not temiz_ad.lower().endswith(uzanti.lower()):
            temiz_ad += uzanti
        yeni_yol = os.path.join(os.path.dirname(hedef), temiz_ad)
        if yeni_yol == hedef:
            return
        if os.path.exists(yeni_yol):
            QMessageBox.warning(self, "Çakışma", "Bu isimde bir dosya veya klasör zaten mevcut.")
            return
        try:
            os.rename(hedef, yeni_yol)
            self.deney_dosyalarini_yenile()
        except Exception as e:
            QMessageBox.critical(self, "Hata", f"Yeniden adlandırılamadı:\n{e}")

    def _secili_dosyayi_sil(self):
        if not self.secili_dosya_yolu or not os.path.exists(self.secili_dosya_yolu):
            return
        ana_dizin = os.path.abspath(self._aktif_deney_klasoru())
        hedef = os.path.abspath(self.secili_dosya_yolu)
        if hedef == ana_dizin:
            return

        if os.path.isdir(hedef):
            if QMessageBox.question(self, "Klasör Silme Onayı", f"'{os.path.basename(hedef)}' klasörü ve içindeki tüm dosyalar kalıcı olarak silinsin mi?") == QMessageBox.Yes:
                shutil.rmtree(hedef, ignore_errors=True)
                self._bos_klasorleri_temizle(ana_dizin)
                self.deney_dosyalarini_yenile()
        else:
            if QMessageBox.question(self, "Onay", "Bu dosya silinsin mi?") == QMessageBox.Yes:
                ust_klasor = os.path.dirname(hedef)
                os.remove(hedef)
                # Dosya silindikten sonra ust klasorler bos kaldiysa ana deney klasorune kadar otomatik sil
                while os.path.abspath(ust_klasor) != ana_dizin and os.path.exists(ust_klasor):
                    if not os.listdir(ust_klasor):
                        os.rmdir(ust_klasor)
                        ust_klasor = os.path.dirname(ust_klasor)
                    else:
                        break
                self.deney_dosyalarini_yenile()

    def _durum_yaz(self, mesaj, renk):
        self.durum_lbl.setText(mesaj)
        self.durum_lbl.setStyleSheet(f"color: {renk};")

    def _analiz_arac_degisti(self, idx):
        ikili_mi = idx in (1, 3, 7)
        self.analiz_dosya2_lbl.setVisible(ikili_mi)
        self.analiz_dosya2.setVisible(ikili_mi)

    def _analiz_durum_yaz(self, mesaj, renk):
        self.analiz_durum_lbl.setText(mesaj)
        self.analiz_durum_lbl.setStyleSheet(f"color: {renk};")

    def _analiz_tamamlandi(self, rapor, hata):
        self.analiz_calistir_btn.setEnabled(True)
        self.analiz_calistir_btn.setText("Analizi Başlat")
        if hata:
            self._analiz_durum_yaz(f"Hata: {hata}", "#f87171")
            return
        self._analiz_durum_yaz("Analiz tamamlandı.", "#34d399")
        self.analiz_sonuc_edit.setPlainText(rapor)

    def _analiz_raporu_kaydet(self):
        metin = self.analiz_sonuc_edit.toPlainText().strip()
        if not metin:
            return
        ad = f"analiz_raporu_{temiz_klasor_adi(self.analiz_dosya1.currentText(), 'sonuc')}.txt"
        yol = os.path.join(self._aktif_deney_klasoru(), ad)
        with open(yol, "w", encoding="utf-8") as f:
            f.write(metin + "\n")
        self.deney_dosyalarini_yenile()
        QMessageBox.information(self, "Kaydedildi", f"Analiz raporu aktif deney klasörüne kaydedildi:\n{yol}")

    def _analizi_baslat(self):
        if self.analiz_dosya1.count() == 0:
            QMessageBox.warning(self, "Dosya Yok", "Aktif deney klasöründe henüz FASTA dosyası yok. Önce arama sekmesinden bir dizi indirin.")
            return
        yol1 = self.analiz_dosya1.currentData()
        yol2 = self.analiz_dosya2.currentData() if self.analiz_dosya2.count() > 0 else None
        arac_idx = self.analiz_arac.currentIndex()
        self.analiz_calistir_btn.setEnabled(False)
        self.analiz_calistir_btn.setText("Çalışıyor...")
        threading.Thread(target=self._arka_plan_analiz, args=(arac_idx, yol1, yol2), daemon=True).start()

    def _arka_plan_analiz(self, arac_idx, yol1, yol2):
        try:
            kayit1 = next(SeqIO.parse(yol1, "fasta"))
            dizi1 = str(kayit1.seq).upper()
            nukleotid_mi = set(dizi1[:500]).issubset(set("ATCGUNRYKMSWBDHV-"))

            if arac_idx in (0, 1):
                prog = "blastn" if nukleotid_mi else "blastp"
                dbtype = "nucl" if nukleotid_mi else "prot"
                blast_bin = _arac_yolu_bul(prog)
                makedb_bin = _arac_yolu_bul("makeblastdb")
                if not blast_bin or not makedb_bin:
                    raise FileNotFoundError(f"Yerel BLAST+ ({prog} / makeblastdb) bulunamadı.")

                # 100.000 bazdan buyuk tam kromozomlarda hiz icin ilk 50.000 bazi ornekle
                sorgu_yol = yol1
                kirpma_notu = ""
                with tempfile.TemporaryDirectory() as tmpdir:
                    if len(dizi1) > 100000:
                        sorgu_yol = os.path.join(tmpdir, "kirpilmis_sorgu.fasta")
                        with open(sorgu_yol, "w", encoding="utf-8") as qf:
                            qf.write(f">{kayit1.id}_ilk50kb\n{dizi1[:50000]}\n")
                        kirpma_notu = " (Not: 27M+ bp kromozom boyutundan dolayı anında sonuç için ilk 50.000 baz tarandı)"

                    # Hizli tablo cikti formati: sseqid, pident, length, qstart, qend, sstart, send, evalue, bitscore, stitle
                    outfmt = "6 sseqid pident length qstart qend sstart send evalue bitscore mismatch gapopen qseq sseq"
                    if arac_idx == 0:
                        self.kopru.analiz_durum.emit(f"Aktif deney arşivi 8 çekirdekle yerel {prog.upper()} ile taranıyor...{kirpma_notu}", "#60a5fa")
                        birlesik_db = os.path.join(tmpdir, "deney_arsiv.fasta")
                        dosya_sayisi = 0
                        with open(birlesik_db, "w", encoding="utf-8") as out_f:
                            for kok, _, dosyalar in os.walk(self._aktif_deney_klasoru()):
                                for fn in sorted(dosyalar):
                                    tam = os.path.join(kok, fn)
                                    if fn.lower().endswith((".fasta", ".fa", ".fna", ".faa")) and os.path.abspath(tam) != os.path.abspath(yol1):
                                        with open(tam, "r", encoding="utf-8", errors="replace") as in_f:
                                            icerik = in_f.read().strip()
                                            if icerik:
                                                out_f.write(icerik + "\n")
                                                dosya_sayisi += 1
                        if dosya_sayisi == 0:
                            raise ValueError("Karşılaştırmak için aktif deney klasöründe en az 1 başka FASTA dosyası daha bulunmalıdır.")
                        db_prefix = os.path.join(tmpdir, "yerel_db")
                        subprocess.run([makedb_bin, "-in", birlesik_db, "-dbtype", dbtype, "-out", db_prefix], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                        res = subprocess.run([blast_bin, "-query", sorgu_yol, "-db", db_prefix, "-outfmt", outfmt, "-max_target_seqs", "15", "-max_hsps", "2", "-num_threads", "8"], capture_output=True, text=True, check=True)
                        baslik_notu = f"Hedef Havuz: Aktif Deney Arşivi ({dosya_sayisi} dosya)"
                    else:
                        if not yol2:
                            raise ValueError("Karşılaştırma için ikinci dosya seçilmedi.")
                        self.kopru.analiz_durum.emit(f"İki dosya arası yerel {prog.upper()} çalıştırılıyor...{kirpma_notu}", "#60a5fa")
                        res = subprocess.run([blast_bin, "-query", sorgu_yol, "-subject", yol2, "-outfmt", outfmt, "-max_hsps", "15"], capture_output=True, text=True, check=True)
                        baslik_notu = f"Hedef Dosya: {os.path.basename(yol2)}"

                birim = "bp" if nukleotid_mi else "aa"
                satirlar = [
                    f"=== YEREL {prog.upper()} SONUÇLARI (HIZLANDIRILMIŞ MOTOR) ===",
                    f"Sorgu: {kayit1.id} ({len(dizi1):,} {birim}){kirpma_notu}",
                    baslik_notu,
                    "=" * 85, ""
                ]
                ham_satirlar = [s for s in res.stdout.strip().splitlines() if s.strip()]
                if not ham_satirlar:
                    satirlar.append("Bu eşik değerlerinde anlamlı bir yerel eşleşme bulunamadı.")
                for i, satir in enumerate(ham_satirlar[:20], 1):
                    parcalar = satir.split("\t")
                    if len(parcalar) >= 13:
                        s_id, pident, aln_len, qs, qe, ss, se, e_val, bits, mm, gaps, qseq, sseq = parcalar[:13]
                        kapsam = (abs(int(qe) - int(qs)) + 1) / min(len(dizi1), 50000) * 100
                        farklar = []
                        q_pos, s_pos = int(qs), int(ss)
                        s_yon = 1 if int(se) >= int(ss) else -1
                        for qb, sb in zip(qseq, sseq):
                            if qb != sb:
                                tip = "Indel (Boşluk)" if (qb == "-" or sb == "-") else "SNP"
                                farklar.append(f"      Pozisyon {q_pos:,} (Hedef {s_pos:,}): {qb} -> {sb}  [{tip}]")
                            if qb != "-":
                                q_pos += 1
                            if sb != "-":
                                s_pos += s_yon
                        satirlar.append(f"[{i}] Hedef Kayıt: {s_id}")
                        satirlar.append(f"    Max Skor: {bits} | Query Cover: %{kapsam:.1f} | E-value: {e_val} | Benzerlik: %{pident} | SNP (Fark): {mm} | Boşluk: {gaps}")
                        satirlar.append(f"    Konumlar -> Sorgu: {qs}-{qe}  |  Hedef: {ss}-{se}")
                        satirlar.append(f"    --- SADECE FARKLI OLAN POZİSYONLAR (Toplam {len(farklar)} fark) ---")
                        if not farklar:
                            satirlar.append("      Hiçbir fark bulunamadı, diziler %100 aynı.")
                        else:
                            satirlar.extend(farklar[:150])
                            if len(farklar) > 150:
                                satirlar.append(f"      ... (Kalan {len(farklar) - 150} farkı görmek için Rapor Olarak Kaydet'i kullanın)")
                        satirlar.append("-" * 85)
                self.kopru.analiz_bitti.emit("\n".join(satirlar), "")

            elif arac_idx == 2:
                prog = "blastn" if nukleotid_mi else "blastp"
                hedef_db = "nt" if nukleotid_mi else "nr"
                sorgu_dizi = dizi1[:4000]
                self.kopru.analiz_durum.emit(f"NCBI Çevrimiçi {prog.upper()} ({hedef_db}) sunucusuna gönderiliyor (1-2 dakika sürebilir)...", "#60a5fa")
                Entrez.email = self.ayarlar.get("email", "kullanici@ornek.com")
                result_handle = NCBIWWW.qblast(prog, hedef_db, sorgu_dizi, hitlist_size=10)
                blast_record = NCBIXML.read(result_handle)
                result_handle.close()
                rapor = [
                    f"=== NCBI ÇEVRİMİÇİ {prog.upper()} SONUÇLARI (Veritabanı: {hedef_db}) ===",
                    f"Sorgu: {kayit1.id} (İlk {len(sorgu_dizi):,} {'bp' if nukleotid_mi else 'aa'} tarandı)",
                    "=" * 85, ""
                ]
                if not blast_record.alignments:
                    rapor.append("Anlamlı bir NCBI BLAST eşleşmesi bulunamadı.")
                for i, aln in enumerate(blast_record.alignments[:10], 1):
                    hsp = aln.hsps[0]
                    pident = (hsp.identities / max(hsp.align_length, 1)) * 100
                    rapor.append(f"[{i}] {aln.title[:110]}")
                    rapor.append(f"    Uzunluk: {aln.length:,} | Skor: {hsp.bits:.1f} bits | E-value: {hsp.expect:.2e} | Benzerlik: %{pident:.2f} ({hsp.identities}/{hsp.align_length})")
                    rapor.append("-" * 85)
                self.kopru.analiz_bitti.emit("\n".join(rapor), "")

            elif arac_idx == 3:
                if not yol2 or not os.path.exists(yol2):
                    raise ValueError("İkili Global Hizalama için '2. Karşılaştırma Dosyası' seçilmelidir.")
                self.kopru.analiz_durum.emit("İki dizi arasında tam uzunluk global hizalama hesaplanıyor...", "#60a5fa")
                kayit2 = next(SeqIO.parse(yol2, "fasta"))
                s1 = dizi1[:20000]
                s2 = str(kayit2.seq).upper()[:20000]
                aligner = Align.PairwiseAligner()
                aligner.mode = "global"
                aligner.match_score = 2.0
                aligner.mismatch_score = -1.0
                aligner.open_gap_score = -2.0
                aligner.extend_gap_score = -0.5
                aln = aligner.align(s1, s2)[0]
                h1, h2 = aln[0], aln[1]
                eslesme = sum(1 for a, b in zip(h1, h2) if a == b and a != "-")
                bosluk = sum(1 for a, b in zip(h1, h2) if a == "-" or b == "-")
                fark = sum(1 for a, b in zip(h1, h2) if a != b and a != "-" and b != "-")
                uz = max(len(h1), 1)
                rapor = [
                    "=== İKİLİ GLOBAL HİZALAMA (NEEDLEMAN-WUNSCH) ===",
                    f"1. Dizi: {kayit1.id} ({len(s1):,} karakter)",
                    f"2. Dizi: {kayit2.id} ({len(s2):,} karakter)",
                    f"Hizalama Skoru: {aln.score:.1f} | Benzerlik: %{(eslesme / uz) * 100:.2f} | Eşleşme: {eslesme:,} | Fark: {fark:,} | Boşluk: {bosluk:,}",
                    "=" * 85, ""
                ]
                onizleme_uz = min(len(h1), 1800)
                for pos in range(0, onizleme_uz, 80):
                    p1 = h1[pos:pos+80]
                    p2 = h2[pos:pos+80]
                    mid = "".join("|" if a == b and a != "-" else (" " if a == "-" or b == "-" else ".") for a, b in zip(p1, p2))
                    rapor.append(f"Dizi1 {pos+1:>5}: {p1}")
                    rapor.append(f"            {mid}")
                    rapor.append(f"Dizi2 {pos+1:>5}: {p2}\n")
                if len(h1) > onizleme_uz:
                    rapor.append(f"... (Toplam {len(h1):,} pozisyonun ilk {onizleme_uz:,} karakteri gösterildi)")
                self.kopru.analiz_bitti.emit("\n".join(rapor), "")

            elif arac_idx == 4:
                if not nukleotid_mi:
                    raise ValueError("ORF ve protein çevirisi yalnızca DNA/RNA dizileri için çalıştırılabilir.")
                self.kopru.analiz_durum.emit("6 okuma çerçevesi taranıyor...", "#60a5fa")
                seq_obj = Seq(dizi1.replace("U", "T"))
                rapor = [f"=== 6 OKUMA ÇERÇEVESİ VE ORF ANALİZİ: {kayit1.id} ===", f"Toplam Uzunluk: {len(seq_obj):,} bp", "=" * 75]
                for iplik_ad, s in [("5'->3' İleri İplik", seq_obj), ("3'->5' Ters Tamamlayıcı İplik", seq_obj.reverse_complement())]:
                    for frame in range(3):
                        alt_dizi = s[frame:]
                        kirpilmis = alt_dizi[:len(alt_dizi) - (len(alt_dizi) % 3)]
                        protein = str(kirpilmis.translate(to_stop=False))
                        parcalar = [p for p in protein.split("*") if len(p) >= 25]
                        en_uzun = max(parcalar, key=len) if parcalar else ""
                        rapor.append(f"\n[{iplik_ad} | Çerçeve +{frame+1}] -> 25+ aa uzunluğunda {len(parcalar)} ORF bulundu.")
                        if en_uzun:
                            ek_nokta = "..." if len(en_uzun) > 95 else ""
                            rapor.append(f"  En Uzun ORF ({len(en_uzun)} aa): {en_uzun[:95]}{ek_nokta}")
                self.kopru.analiz_bitti.emit("\n".join(rapor), "")

            elif arac_idx == 5:
                self.kopru.analiz_durum.emit("Dizi istatistikleri hesaplanıyor...", "#60a5fa")
                seq_obj = Seq(dizi1)
                rapor = [f"=== DİZİ İSTATİSTİKLERİ: {kayit1.id} ===", f"Açıklama: {kayit1.description}", f"Toplam Uzunluk: {len(dizi1):,}", "=" * 75]
                for baz in sorted(set(dizi1)):
                    sayi = dizi1.count(baz)
                    rapor.append(f"  {baz}: {sayi:,}  (%{(sayi/len(dizi1))*100:.2f})")
                if nukleotid_mi:
                    gc = ((dizi1.count("G") + dizi1.count("C")) / len(dizi1)) * 100
                    rc = str(seq_obj.reverse_complement())
                    rapor.append(f"\nGC Oranı: %{gc:.2f} | AT Oranı: %{100-gc:.2f}")
                    rapor.append("\n--- TERS TAMAMLAYICI (REVERSE COMPLEMENT) FASTA ---")
                    rapor.append(f">{kayit1.id}_reverse_complement\n" + "\n".join([rc[j:j+70] for j in range(0, len(rc), 70)]))
                self.kopru.analiz_bitti.emit("\n".join(rapor), "")
            elif arac_idx == 6:
                self.kopru.analiz_durum.emit("Aktif deney klasöründeki türler toplanıyor ve genetik uzaklık matrisi hesaplanıyor...", "#60a5fa")
                ornekler = []
                kullanilan_adlar = set()
                for kok, _, dosyalar in os.walk(self._aktif_deney_klasoru()):
                    for fn in sorted(dosyalar):
                        if fn.lower().endswith((".fasta", ".fa", ".fna", ".faa")):
                            tam = os.path.join(kok, fn)
                            try:
                                kayit = next(SeqIO.parse(tam, "fasta"))
                                dizi = str(kayit.seq).upper()
                                if len(dizi) < 30:
                                    continue
                                ust_klasor = os.path.basename(os.path.dirname(os.path.dirname(tam)))
                                etiket = f"{ust_klasor} ({kayit.id})"
                                etiket = re.sub(r"[^A-Za-z0-9_(). -]", "", etiket)[:40]
                                if etiket in kullanilan_adlar:
                                    etiket = f"{etiket}_{len(ornekler)+1}"
                                kullanilan_adlar.add(etiket)
                                ornekler.append((etiket, dizi[:20000], os.path.abspath(tam) == os.path.abspath(yol1)))
                            except Exception:
                                continue

                if len(ornekler) < 3:
                    raise ValueError(f"Filogenetik ağaç çizmek için aktif deney klasöründe en az 3 farklı FASTA dosyası olmalıdır (Şu an {len(ornekler)} adet bulundu).")

                n = len(ornekler)
                aligner = Align.PairwiseAligner()
                aligner.mode = "global"
                aligner.match_score = 2.0
                aligner.mismatch_score = -1.0
                aligner.open_gap_score = -2.0
                aligner.extend_gap_score = -0.5

                matris = []
                uzaklik_sozlugu = {o[0]: {} for o in ornekler}
                for i in range(n):
                    satir = []
                    for j in range(i + 1):
                        if i == j:
                            satir.append(0.0)
                        else:
                            self.kopru.analiz_durum.emit(f"Hizalanıyor ({i+1}/{n}): {ornekler[i][0]} <-> {ornekler[j][0]}...", "#60a5fa")
                            s1, s2 = ornekler[i][1], ornekler[j][1]
                            aln = aligner.align(s1, s2)[0]
                            eslesme = sum(1 for a, b in zip(aln[0], aln[1]) if a == b and a != "-")
                            uzunluk = max(len(aln[0]), 1)
                            uzaklik = round(1.0 - (eslesme / uzunluk), 5)
                            uzaklik = max(uzaklik, 0.00001)
                            satir.append(uzaklik)
                            uzaklik_sozlugu[ornekler[i][0]][ornekler[j][0]] = uzaklik
                            uzaklik_sozlugu[ornekler[j][0]][ornekler[i][0]] = uzaklik
                    matris.append(satir)

                isimler = [o[0] for o in ornekler]
                dm = DistanceMatrix(isimler, matris)
                constructor = DistanceTreeConstructor()
                upgma_agac = constructor.upgma(dm)
                for clade in upgma_agac.get_nonterminals():
                    clade.name = ""

                referans_ad = next((o[0] for o in ornekler if o[2]), ornekler[0][0])
                sirali_akrabalar = sorted(uzaklik_sozlugu[referans_ad].items(), key=lambda x: x[1])

                ozet_satirlari = [
                    "=== EVRİMSEL AKRABALIK ÖZETİ (KOLAY OKUMA TABLOSU) ===",
                    f"Referans Alınan Merkez Tür: {referans_ad}",
                    "-" * 85
                ]
                for sira, (tur_ad, mesafe) in enumerate(sirali_akrabalar, 1):
                    benzerlik = (1.0 - mesafe) * 100
                    fark_yuzde = mesafe * 100
                    ozet_satirlari.append(f"  {sira}. En Yakın Akraba: {tur_ad:<38} | Genetik Benzerlik: %{benzerlik:.2f} (Fark: %{fark_yuzde:.2f})")

                newick_str = io.StringIO()
                Phylo.write(upgma_agac, newick_str, "newick")

                rapor = ozet_satirlari + [
                    "",
                    "=== İKİLİ GENETİK UZAKLIK MATRİSİ (0.000 = Özdeş | Sayı büyüdükçe uzaklık artar) ===",
                    str(dm),
                    "",
                    "=== NEWICK AĞAÇ VERİSİ (.nwk) ===",
                    newick_str.getvalue().strip(),
                    "",
                    "Not: Renkli görsel filogenetik ağaç ayrı grafik penceresinde açıldı."
                ]
                self.kopru.analiz_bitti.emit("\n".join(rapor), "")
                self.kopru.agac_ciz.emit(upgma_agac, referans_ad)

            elif arac_idx == 7:
                if not yol2 or not os.path.exists(yol2):
                    raise ValueError("Mutasyon Etki Analizi için '2. Karşılaştırma Dosyası' seçilmelidir.")

                self.kopru.analiz_durum.emit("Kodonlar çevriliyor ve SNP mutasyonlarının protein etkisi analiz ediliyor...", "#60a5fa")
                kayit1 = next(SeqIO.parse(yol1, "fasta"))
                kayit2 = next(SeqIO.parse(yol2, "fasta"))

                # Mitokondriyal DNA ise NCBI Tablo 2 (Vertebrate Mitochondrial), degilse Tablo 1 (Standard)
                baslik_birlesik = (kayit1.description + " " + kayit2.description).lower()
                mitokondri_mi = any(k in baslik_birlesik for k in ["mitochondri", "mtdna", "cytochrome", "cox1", "nd1", "nd2", "atp6"])
                tablo_id = 2 if mitokondri_mi else 1
                tablo = CodonTable.unambiguous_dna_by_id[tablo_id]

                aa_sinif = {
                    "A": "Apolar", "V": "Apolar", "L": "Apolar", "I": "Apolar", "M": "Apolar", "F": "Aromatik", "W": "Aromatik", "P": "Apolar",
                    "G": "Özel", "S": "Polar", "T": "Polar", "C": "Polar", "Y": "Aromatik/Polar", "N": "Polar", "Q": "Polar",
                    "D": "Asidik (-)", "E": "Asidik (-)", "K": "Bazik (+)", "R": "Bazik (+)", "H": "Bazik (+)", "*": "STOP"
                }

                s1 = str(kayit1.seq).upper()[:18000]
                s2 = str(kayit2.seq).upper()[:18000]

                aligner = Align.PairwiseAligner()
                aligner.mode = "global"
                aligner.match_score = 2.0
                aligner.mismatch_score = -1.0
                aligner.open_gap_score = -3.0
                aligner.extend_gap_score = -0.5

                aln = aligner.align(s1, s2)[0]
                hizali1, hizali2 = aln[0], aln[1]

                # Hizali dizilerden bosluksuz kodon bloklarini (3'lu) karsilastir
                ref_kodon_dizisi = []
                mut_kodon_dizisi = []
                ref_poz = 0
                frameshift_sayisi = 0

                for a, b in zip(hizali1, hizali2):
                    if a != "-" and b != "-":
                        ref_poz += 1
                        ref_kodon_dizisi.append((ref_poz, a, b))
                    elif (a == "-") != (b == "-"):
                        frameshift_sayisi += 1

                sessiz_liste = []
                missense_liste = []
                nonsense_liste = []

                toplam_kodon = len(ref_kodon_dizisi) // 3
                for k_idx in range(toplam_kodon):
                    uclu = ref_kodon_dizisi[k_idx * 3 : (k_idx + 1) * 3]
                    k1 = "".join(x[1] for x in uclu)
                    k2 = "".join(x[2] for x in uclu)
                    if k1 == k2:
                        continue
                    if any(baz not in "ATGC" for baz in k1 + k2):
                        continue

                    aa1 = "*" if k1 in tablo.stop_codons else tablo.forward_table.get(k1, "?")
                    aa2 = "*" if k2 in tablo.stop_codons else tablo.forward_table.get(k2, "?")
                    baslangic_baz = uclu[0][0]
                    kodon_no = k_idx + 1

                    if aa2 == "*" and aa1 != "*":
                        nonsense_liste.append(f"  [ANLAMSIZ / NONSENSE] Kodon #{kodon_no} (Baz {baslangic_baz}): {k1} -> {k2} | {aa1} -> STOP (*) [KRİTİK ERKEN DURMA]")
                    elif aa1 == aa2:
                        sessiz_liste.append(f"  [SESSİZ / SYNONYMOUS] Kodon #{kodon_no} (Baz {baslangic_baz}): {k1} -> {k2} | {aa1} -> {aa2} (Amino asit korundu)")
                    else:
                        s1_tip = aa_sinif.get(aa1, "?")
                        s2_tip = aa_sinif.get(aa2, "?")
                        kimya_notu = "Kimyasal sınıf KORUNDU" if s1_tip == s2_tip else f"Kimyasal sınıf DEĞİŞTİ ({s1_tip} -> {s2_tip})"
                        missense_liste.append(f"  [YANLIŞ ANLAMLI / MISSENSE] Kodon #{kodon_no} (Baz {baslangic_baz}): {k1} -> {k2} | {aa1} -> {aa2} | {kimya_notu}")

                rapor = [
                    "=== MUTASYON ETKİ ANALİZİ (KODON & AMİNO ASİT SINIFLANDIRMASI) ===",
                    f"Referans (1. Dosya): {kayit1.id} — {kayit1.description[:60]}",
                    f"Sorgu    (2. Dosya): {kayit2.id} — {kayit2.description[:60]}",
                    f"Kullanılan Genetik Kod Tablosu: {'NCBI Tablo 2 (Omurgalı Mitokondriyal)' if tablo_id == 2 else 'NCBI Tablo 1 (Standart Nükleer)'}",
                    f"Taranan Kodon Sayısı: {toplam_kodon} ({toplam_kodon * 3} baz)",
                    "=" * 85,
                    "ÖZET DAĞILIM:",
                    f"  • Sessiz (Synonymous) Mutasyon Sayısı       : {len(sessiz_liste)} (Protein dizisini değiştirmez)",
                    f"  • Yanlış Anlamlı (Missense) Mutasyon Sayısı : {len(missense_liste)} (Amino asidi değiştirir)",
                    f"  • Anlamsız (Nonsense / STOP) Mutasyon Sayısı: {len(nonsense_liste)} (Proteini erken keser)",
                    f"  • Hizalama Boşluğu / InDel Farkı (Baz)      : {frameshift_sayisi}",
                    "=" * 85,
                    "",
                    "1. ANLAMSIZ (NONSENSE) MUTASYONLAR (Yüksek Etki):",
                    *(nonsense_liste[:50] if nonsense_liste else ["  Tespit edilmedi."]),
                    "",
                    "2. YANLIŞ ANLAMLI (MISSENSE) MUTASYONLAR (Amino Asit Değişimi):",
                    *(missense_liste[:120] if missense_liste else ["  Tespit edilmedi."]),
                    *( [f"  ... (Toplam {len(missense_liste)} missense mutasyonun ilk 120 tanesi gösterildi)"] if len(missense_liste) > 120 else [] ),
                    "",
                    "3. SESSİZ (SYNONYMOUS) MUTASYONLAR (Nötr Kodon Değişimi):",
                    *(sessiz_liste[:120] if sessiz_liste else ["  Tespit edilmedi."]),
                    *( [f"  ... (Toplam {len(sessiz_liste)} sessiz mutasyonun ilk 120 tanesi gösterildi)"] if len(sessiz_liste) > 120 else [] )
                ]
                self.kopru.analiz_bitti.emit("\n".join(rapor), "")
            else:
                raise ValueError(f"Desteklenmeyen analiz aracı seçimi (indeks: {arac_idx}).")

        except Exception as e:
            self.kopru.analiz_bitti.emit("", str(e))

    def aramayi_baslat(self):
        ham_term = self.term_edit.text().strip()
        if not ham_term:
            return
        self.ara_btn.setEnabled(False)
        self.ara_btn.setText("Taranıyor...")
        kaynak_tipi, db = VERITABANLARI[self.ayarlar["veritabani"]]
        term = ham_term
        gcms_modu = False

        eslesme = re.search(r"\(([^)]+)\)\s*$", ham_term)
        if eslesme:
            etiket = eslesme.group(1).strip().lower()
            temiz_ad = ham_term[:eslesme.start()].strip()
            if temiz_ad:
                term = temiz_ad
                if etiket in ("gc-ms", "gcms", "gc/ms"):
                    kaynak_tipi, db = "ncbi", "pubmed"
                    gcms_modu = True
                elif etiket in ("nuccore", "nucleotide", "dna", "rna"):
                    kaynak_tipi, db = "ncbi", "nucleotide"
                elif etiket in ("protein", "prot"):
                    kaynak_tipi, db = "ncbi", "protein"
                elif etiket in ("pubmed", "makale", "literatur", "literatür"):
                    kaynak_tipi, db = "ncbi", "pubmed"
                elif etiket in ("uniprot", "swissprot"):
                    kaynak_tipi, db = "uniprot", "uniprotkb"
                elif etiket in ("pdb", "rcsb", "3d"):
                    kaynak_tipi, db = "pdb", "rcsb"

        akilli_kullan = False if gcms_modu else self.ayarlar["akilli"]
        if gcms_modu:
            term = chr(34) + term + chr(34) + "[Title/Abstract] AND (" + chr(34) + "GC-MS" + chr(34) + "[Title/Abstract] OR " + chr(34) + "gas chromatography-mass spectrometry" + chr(34) + "[Title/Abstract] OR " + chr(34) + "essential oil composition" + chr(34) + "[Title/Abstract])"
        threading.Thread(
            target=self._arka_plan_arama,
            args=(self.aktif_deney, term, kaynak_tipi, db, self.kayit_slider.value(), self.ayarlar["model"], akilli_kullan, self.ayarlar["refseq"], self.ayarlar["acikla"], self.ayarlar["email"]),
            daemon=True
        ).start()

    def _arka_plan_arama(self, hedef_deney, term, kaynak_tipi, db, record_count, ai_model, akilli, sadece_refseq, ai_acikla, email):
        Entrez.email = email
        arama_terimi = term
        try:
            if akilli:
                hizli_sonuc, aninda = hizli_sorgu_coz(term)
                if aninda and hizli_sonuc:
                    temiz = hizli_sonuc
                else:
                    self.kopru.durum.emit(f"{ai_model} sorguyu hazırlıyor...", "#60a5fa")
                    sorgu_prompt = f"Translate this biological search request into an exact English NCBI {db} query using field tags like [Organism] and [Title] (e.g. Homo neanderthalensis[Organism] AND mitochondrion[Title]). Fix any typos. Return ONLY the raw query string. Request: {term}" if kaynak_tipi == "ncbi" else f"Convert this Turkish biological search request into concise English keywords for {db.upper()}. Return ONLY keywords. Request: {term}"
                    ceviri = ollama_sor(sorgu_prompt, model=ai_model)
                    temiz = ceviri.replace("```", "").strip().splitlines()[0] if ceviri else temel_tr_en_cevir(term)
                    ob = onbellek_yukle()
                    ob["sorgu_onbellek"][term.strip().lower()] = temiz
                    onbellek_kaydet(ob)
                if kaynak_tipi == "ncbi" and sadece_refseq and db in ["nucleotide", "protein"] and "refseq" not in temiz.lower():
                    temiz = f"({temiz}) AND srcdb_refseq[PROP]"
                arama_terimi = temiz
            self.kopru.durum.emit(f"{db.upper()} taranıyor... | Sorgu: {arama_terimi}", "#34d399")
            ham_liste = []
            if kaynak_tipi == "uniprot":
                q = urllib.parse.quote(arama_terimi + (" AND reviewed:true" if sadece_refseq else ""))
                with urllib.request.urlopen(f"https://rest.uniprot.org/uniprotkb/search?query={q}&size={record_count}&format=json", timeout=30) as resp:
                    sonuclar = json.loads(resp.read().decode("utf-8")).get("results", [])
                basliklar = []
                for item in sonuclar:
                    acc = item.get("primaryAccession", "-")
                    org = item.get("organism", {}).get("scientificName", "-")
                    prot_name = item.get("proteinDescription", {}).get("recommendedName", {}).get("fullName", {}).get("value", "Protein")
                    seq = item.get("sequence", {}).get("value", "")
                    baslik = f"{prot_name} [{org}]"
                    fasta_str = f">{acc} {baslik}\n" + "\n".join([seq[j:j+60] for j in range(0, len(seq), 60)])
                    basliklar.append(baslik)
                    ham_liste.append({"acc": acc, "baslik": baslik, "org": org, "uz": len(seq), "fasta": fasta_str, "url": f"https://www.uniprot.org/uniprotkb/{acc}/entry", "dosya_ext": "fasta"})
                aciklamalar = toplu_turkce_acikla(basliklar, "UniProt", ai_model) if (ai_acikla and ham_liste) else {}
                for i, k in enumerate(ham_liste):
                    k["tr_not"] = aciklamalar.get(str(i), "")
            elif kaynak_tipi == "pdb":
                payload = json.dumps({"query": {"type": "terminal", "service": "full_text", "parameters": {"value": arama_terimi}}, "return_type": "entry", "request_options": {"paginate": {"start": 0, "rows": record_count}}}).encode("utf-8")
                req = urllib.request.Request("https://search.rcsb.org/rcsbsearch/v2/query", data=payload, headers={"Content-Type": "application/json"})
                with urllib.request.urlopen(req, timeout=30) as resp:
                    pdb_ids = [r["identifier"] for r in json.loads(resp.read().decode("utf-8")).get("result_set", [])]
                basliklar = []
                for pid in pdb_ids:
                    with urllib.request.urlopen(f"https://data.rcsb.org/rest/v1/core/entry/{pid}", timeout=20) as resp:
                        title = json.loads(resp.read().decode("utf-8")).get("struct", {}).get("title", pid)
                    with urllib.request.urlopen(f"https://www.rcsb.org/fasta/entry/{pid}", timeout=20) as fresp:
                        fasta_str = fresp.read().decode("utf-8")
                    basliklar.append(title)
                    ham_liste.append({"acc": pid, "baslik": title, "org": "PDB_3D_Structure", "uz": len(fasta_str), "fasta": fasta_str, "url": f"https://www.rcsb.org/structure/{pid}", "dosya_ext": "fasta"})
                aciklamalar = toplu_turkce_acikla(basliklar, "RCSB PDB", ai_model) if (ai_acikla and ham_liste) else {}
                for i, k in enumerate(ham_liste):
                    k["tr_not"] = aciklamalar.get(str(i), "")
            elif kaynak_tipi == "ncbi":
                sh = Entrez.esearch(db=db, term=arama_terimi, retmax=record_count, sort="relevance")
                sr = Entrez.read(sh)
                sh.close()
                id_list = sr["IdList"]
                if not id_list and sadece_refseq and db in ["nucleotide", "protein"]:
                    sh = Entrez.esearch(db=db, term=arama_terimi.replace(" AND srcdb_refseq[PROP]", ""), retmax=record_count, sort="relevance")
                    sr = Entrez.read(sh)
                    sh.close()
                    id_list = sr["IdList"]
                if id_list and db in ["nucleotide", "protein"]:
                    sum_h = Entrez.esummary(db=db, id=",".join(id_list))
                    summaries = Entrez.read(sum_h)
                    sum_h.close()
                    fasta_h = Entrez.efetch(db=db, id=",".join(id_list), rettype="fasta", retmode="text")
                    fasta_text = fasta_h.read()
                    fasta_h.close()
                    fasta_parcalari = [">" + b.strip() for b in fasta_text.split(">") if b.strip()]
                    basliklar = [item.get("Title", "-") for item in summaries]
                    aciklamalar = toplu_turkce_acikla(basliklar, f"NCBI {db}", ai_model) if ai_acikla else {}
                    for i, item in enumerate(summaries):
                        acc_no = item.get("Caption", item.get("Id", "-"))
                        ham_liste.append({"acc": acc_no, "baslik": item.get("Title", "-"), "org": "", "uz": int(item.get("Length", 0)), "fasta": fasta_parcalari[i] if i < len(fasta_parcalari) else "", "url": f"https://www.ncbi.nlm.nih.gov/{db}/{acc_no}", "tr_not": aciklamalar.get(str(i), ""), "dosya_ext": "fasta"})
                elif id_list and db == "pubmed":
                    fh = Entrez.efetch(db="pubmed", id=",".join(id_list), retmode="xml")
                    articles = Entrez.read(fh)
                    fh.close()
                    pub_list = articles.get("PubmedArticle", [])
                    basliklar = [a["MedlineCitation"]["Article"].get("ArticleTitle", "") for a in pub_list]
                    aciklamalar = toplu_turkce_acikla(basliklar, "PubMed", ai_model) if ai_acikla else {}
                    for i, article in enumerate(pub_list):
                        medline = article["MedlineCitation"]
                        pmid = str(medline.get("PMID", i))
                        art = medline["Article"]
                        baslik = re.sub(r"<[^>]+>", "", str(art.get("ArticleTitle", "Başlık Yok")))
                        ozet = " ".join(re.sub(r"<[^>]+>", "", str(p)) for p in art.get("Abstract", {}).get("AbstractText", ["Özet yok."]))
                        ham_liste.append({"acc": f"PMID_{pmid}", "baslik": baslik, "org": "PubMed_Makale", "uz": len(ozet), "fasta": f"PMID: {pmid}\nBaslik: {baslik}\n\n{ozet}", "url": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/", "tr_not": aciklamalar.get(str(i), ""), "dosya_ext": "txt"})
                    if db == "pubmed" and "pub_list" in locals() and ("GC-MS" in arama_terimi or "essential oil" in arama_terimi):
                        self.kopru.durum.emit("PMC tam metin ve özetlerden GC-MS bileşikleri ayıklanıyor...", "#38bdf8")
                        self.deney_oturumlari[hedef_deney + "_gcms_df"] = _gcms_verisi_ayikla(pub_list, ai_model)
                elif id_list and db in ["gene", "assembly", "sra", "taxonomy"]:
                    sum_h = Entrez.esummary(db=db, id=",".join(id_list))
                    raw_sum = Entrez.read(sum_h)
                    sum_h.close()
                    if isinstance(raw_sum, dict) and "DocumentSummarySet" in raw_sum:
                        summaries = raw_sum["DocumentSummarySet"].get("DocumentSummary", [])
                    elif isinstance(raw_sum, list):
                        summaries = raw_sum
                    else:
                        summaries = []
                    basliklar = []
                    gecici = []
                    for idx_s, item in enumerate(summaries):
                        rec_id = str(getattr(item, "attributes", {}).get("uid", item.get("Id", id_list[idx_s] if idx_s < len(id_list) else idx_s)))
                        if db == "gene":
                            ad = str(item.get("Name", rec_id))
                            aciklama = str(item.get("Description", ""))
                            org_d = item.get("Organism", {})
                            org_ad = str(org_d.get("ScientificName", "")) if isinstance(org_d, dict) else str(org_d)
                            baslik = f"{ad}: {aciklama} [{org_ad}]".strip()
                            ozet_txt = f"Gene ID: {rec_id}\nSembol: {ad}\nOrganizma: {org_ad}\nAçıklama: {aciklama}\nÖzet: {item.get('Summary', '-')}"
                        elif db == "assembly":
                            ad = str(item.get("AssemblyAccession", rec_id))
                            org_ad = str(item.get("SpeciesName", item.get("Organism", "")))
                            baslik = f"{ad} — {item.get('AssemblyName', '')} [{org_ad}]".strip()
                            ozet_txt = f"Assembly: {ad}\nAdı: {item.get('AssemblyName', '-')}\nOrganizma: {org_ad}\nDurum: {item.get('AssemblyStatus', '-')}\nAçıklama: {item.get('AssemblyDescription', '-')}"
                        elif db == "taxonomy":
                            org_ad = str(item.get("ScientificName", rec_id))
                            ortak = str(item.get("CommonName", ""))
                            baslik = f"{org_ad}" + (f" ({ortak})" if ortak else "")
                            ozet_txt = f"TaxID: {rec_id}\nBilimsel Ad: {org_ad}\nYaygın Ad: {ortak or '-'}\nSıra (Rank): {item.get('Rank', '-')}\nBölüm: {item.get('Division', '-')}"
                        else:  # sra
                            org_ad = "SRA_NGS"
                            exp_xml = str(item.get("ExpXml", ""))
                            m_t = re.search(r"<Title>(.*?)</Title>", exp_xml)
                            baslik = m_t.group(1) if m_t else f"SRA Kaydı {rec_id}"
                            ozet_txt = f"SRA ID: {rec_id}\nBaşlık: {baslik}\nDetay:\n{exp_xml[:1500]}"
                        basliklar.append(baslik)
                        gecici.append((rec_id, baslik, org_ad, ozet_txt))
                    aciklamalar = toplu_turkce_acikla(basliklar, f"NCBI {db}", ai_model) if (ai_acikla and gecici) else {}
                    for i, (rec_id, baslik, org_ad, ozet_txt) in enumerate(gecici):
                        ham_liste.append({
                            "acc": f"{db.upper()}_{rec_id}",
                            "baslik": baslik,
                            "org": org_ad,
                            "uz": len(ozet_txt),
                            "fasta": ozet_txt,
                            "url": f"https://www.ncbi.nlm.nih.gov/{db}/{rec_id}",
                            "tr_not": aciklamalar.get(str(i), ""),
                            "dosya_ext": "txt"
                        })
            self.deney_oturumlari[hedef_deney] = {"kayitlar": ham_liste, "konu": term, "db": db}
            deney_ozet_guncelle(os.path.join(os.path.expanduser(self.ayarlar["ana_yol"]), temiz_klasor_adi(hedef_deney, "Genel_Deney")), hedef_deney, {"tip": "arama", "veritabani": db, "istek": term, "sorgu": arama_terimi, "bulunan": len(ham_liste)})
            self.kopru.bitti.emit(arama_terimi, "")
        except Exception as e:
            self.kopru.bitti.emit(arama_terimi, str(e))

    def _arama_tamamlandi(self, arama_terimi, hata):
        self.ara_btn.setEnabled(True)
        self.ara_btn.setText("Ara ve Getir")
        if hata:
            self._durum_yaz(f"Hata: {hata}", "#f87171")
            return
        self._sonuclari_ciz(arama_terimi)

    def _sonuclari_ciz(self, arama_terimi=""):
        while self.sonuc_duzen.count():
            c = self.sonuc_duzen.takeAt(0)
            if c.widget():
                c.widget().deleteLater()
        oturum = self.deney_oturumlari.get(self.aktif_deney, {"kayitlar": [], "konu": "", "db": ""})
        kayitlar = oturum["kayitlar"]
        if not kayitlar:
            self._varsayilan_durum_yaz()
            return
        self._durum_yaz(f"{len(kayitlar)} kayıt bulundu. | Aktif Deney: {self.aktif_deney}", "#34d399")
        gcms_df = self.deney_oturumlari.get(self.aktif_deney + "_gcms_df", None)
        if gcms_df is not None and not gcms_df.empty:
            gcms_bar = QFrame()
            gcms_bar.setStyleSheet("background-color: #0f2942; border: 1px solid #0284c7; border-radius: 8px; padding: 8px;")
            gb_lay = QHBoxLayout(gcms_bar)
            gb_lbl = QLabel(f"🧪 Literatürden {len(gcms_df)} GC-MS bileşiği ayıklandı (PMC tam metin tabloları + özetler).")
            gb_lbl.setStyleSheet("color: #e0f2fe; font-weight: bold;")
            gb_lay.addWidget(gb_lbl, 1)
            btn_xlsx = QPushButton("📊 Excel (.xlsx) Kaydet ve Aç")
            btn_xlsx.setStyleSheet("background-color: #0284c7; color: white; font-weight: bold; padding: 6px 12px; border-radius: 5px;")
            def _excel_kaydet():
                deney_klasor = os.path.join(os.path.expanduser(self.ayarlar["ana_yol"]), temiz_klasor_adi(self.aktif_deney, "Genel_Deney"))
                os.makedirs(deney_klasor, exist_ok=True)
                hedef_xlsx = os.path.join(deney_klasor, f"GCMS_Bilesim_{temiz_klasor_adi(oturum['konu'], 'Analiz')[:35]}.xlsx")
                _excel_guzel_kaydet(gcms_df, hedef_xlsx)
                self._durum_yaz(f"Excel kaydedildi: {hedef_xlsx}", "#34d399")
                if hasattr(self, "sekme_molekul_tarama"):
                    self.sekme_molekul_tarama.dosya_yolu = hedef_xlsx
                    self.sekme_molekul_tarama.lbl_durum.setText(f"Seçilen dosya: {os.path.basename(hedef_xlsx)}")
                    self.sekme_molekul_tarama.lbl_durum.setStyleSheet("color: #38bdf8; font-weight: bold;")
                    self.sekme_molekul_tarama.btn_baslat.setEnabled(True)
                self.deney_dosyalarini_yenile()
                self._excel_penceresi_ac(hedef_xlsx)
            btn_xlsx.clicked.connect(_excel_kaydet)
            gb_lay.addWidget(btn_xlsx)
            self.sonuc_duzen.addWidget(gcms_bar)
        konu_slug = temiz_klasor_adi(oturum["konu"], "genel_arama")
        deney_slug = temiz_klasor_adi(self.aktif_deney, "Genel_Deney")
        ana_kayit_yolu = self.ayarlar["ana_yol"]
        alt_klasor_modu = self.ayarlar["klasor_modu"]
        for k in kayitlar:
            acc_no, baslik, icerik, uz, ext = k["acc"], k["baslik"], k["fasta"], k["uz"], k.get("dosya_ext", "fasta")
            canli_slug = organizma_ayikla(baslik, k)
            hedef_canli, hedef_konu = (canli_slug, konu_slug) if alt_klasor_modu == "Canlı Adı / Arama Konusu" else ((canli_slug, "") if alt_klasor_modu == "Sadece Canlı Adı" else ("", konu_slug))
            gc_bilgi = ""
            if icerik.startswith(">") and oturum["db"] == "nucleotide":
                saf_dizi = "".join(icerik.splitlines()[1:]).upper()
                if saf_dizi:
                    gc = ((saf_dizi.count("G") + saf_dizi.count("C")) / len(saf_dizi)) * 100
                    gc_bilgi = f"  |  GC Oranı: %{gc:.2f}"
            kart = QFrame()
            kart.setObjectName("Card")
            k_duzen = QHBoxLayout(kart)
            sol = QVBoxLayout()
            b_lbl = QLabel(f"{acc_no} — {baslik[:95]}")
            b_lbl.setStyleSheet("font-size: 15px; font-weight: bold; color: #f9fafb;")
            sol.addWidget(b_lbl)
            if k.get("tr_not"):
                n_lbl = QLabel("Türkçe Açıklama: " + str(k["tr_not"]))
                n_lbl.setWordWrap(True)
                n_lbl.setStyleSheet("color: #93c5fd;")
                sol.addWidget(n_lbl)
            yol_onizleme = os.path.join(ana_kayit_yolu, deney_slug, hedef_canli, hedef_konu, f"{acc_no}.{ext}")
            u_lbl = QLabel(f"Uzunluk: {uz:,}{gc_bilgi}\nHedef: {yol_onizleme}")
            u_lbl.setStyleSheet("color: #9ca3af; font-size: 12px;")
            sol.addWidget(u_lbl)
            if icerik:
                on_box = QTextEdit()
                on_box.setReadOnly(True)
                on_box.setMaximumHeight(85)
                on_box.setFont(_mono_font(11))
                on_box.setPlainText(icerik[:1500])
                sol.addWidget(on_box)
            k_duzen.addLayout(sol, 1)
            sag = QVBoxLayout()
            sag.addWidget(QLabel("Alt Klasör Adı:"))
            k_edit = QLineEdit(hedef_konu if hedef_konu else hedef_canli)
            k_edit.setFixedWidth(190)
            sag.addWidget(k_edit)
            btn_kaydet = QPushButton(f"Kaydet (.{ext})")
            btn_kaydet.setObjectName("Primary")
            btn_kaydet.clicked.connect(lambda _, e=k_edit, d_s=deney_slug, c_s=hedef_canli, m=alt_klasor_modu, a=acc_no, ex=ext, dt=icerik: self._kaydet_aksiyon(e, d_s, c_s, m, a, ex, dt))
            sag.addWidget(btn_kaydet)
            btn_git = QPushButton("Kaynağa Git")
            btn_git.clicked.connect(lambda _, u=k["url"]: webbrowser.open(u))
            sag.addWidget(btn_git)
            sag.addStretch()
            k_duzen.addLayout(sag)
            self.sonuc_duzen.addWidget(kart)

    def _kaydet_aksiyon(self, entry, d_slug, c_slug, mod, a_no, f_ext, data):
        son_konu = temiz_klasor_adi(entry.text(), "genel")
        kaydedilen = fasta_diske_kaydet(self.ayarlar["ana_yol"], d_slug, c_slug if mod == "Canlı Adı / Arama Konusu" else "", son_konu, f"{a_no}.{f_ext}", data)
        self.deney_dosyalarini_yenile()
        QMessageBox.information(self, "Kaydedildi", f"Dosya aktif deney klasörüne kaydedildi:\n{kaydedilen}")

    def _filogenetik_agac_penceresi_ac(self, agac, referans_ad):
        plt.style.use("dark_background")
        fig, ax = plt.subplots(figsize=(11, 6.5), dpi=110)
        fig.patch.set_facecolor("#0f172a")
        ax.set_facecolor("#1e293b")
        Phylo.draw(
            agac,
            axes=ax,
            do_show=False,
            show_confidence=False,
            branch_labels=lambda c: f"{c.branch_length:.3f}" if c.branch_length and c.branch_length > 0.002 else ""
        )
        for txt in ax.texts:
            txt.set_fontsize(10)
            if referans_ad in txt.get_text():
                txt.set_color("#38bdf8")
                txt.set_fontweight("bold")
            elif txt.get_text().replace(".", "").isdigit():
                txt.set_color("#94a3b8")
                txt.set_fontsize(8)
            else:
                txt.set_color("#f8fafc")
        ax.set_title(f"Evrimsel Filogenetik Ağaç (Referans: {referans_ad})", color="#f8fafc", fontsize=13, fontweight="bold", pad=14)
        ax.set_xlabel("Evrimsel Genetik Uzaklık (Baz Farkı Oranı)", color="#cbd5e1", fontsize=10)
        ax.set_ylabel("Türler / Örnekler", color="#cbd5e1", fontsize=10)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_color("#475569")
        ax.spines["bottom"].set_color("#475569")
        ax.tick_params(colors="#94a3b8")
        plt.tight_layout()
        plt.show()

    def _ucboyut_kaynak_degisti(self, idx):
        if idx == 0:
            self.ucboyut_girdi.setPlaceholderText("Örn: 3S98, 1E3G, 6LU7 veya Insulin...")
        elif idx == 1:
            self.ucboyut_girdi.setPlaceholderText("UniProt ID girin: Örn: P17181 (IFNAR1), P01308 (İnsülin), P04637 (p53)...")
        else:
            self.ucboyut_girdi.setPlaceholderText("Örn: Ciprofloxacin, Thymol, Carvacrol, Quercetin veya CID (2764)...")

    def _ucboyut_baslat(self):
        sorgu = self.ucboyut_girdi.text().strip()
        if not sorgu:
            QMessageBox.warning(self, "Eksik Bilgi", "Lütfen bir PDB ID, protein adı veya kimyasal bileşik adı girin.")
            return
        kaynak_idx = self.ucboyut_kaynak.currentIndex()
        stil_idx = self.ucboyut_stil.currentIndex()
        self.ucboyut_btn.setEnabled(False)
        self.ucboyut_durum.setStyleSheet("color: #60a5fa;")
        self.ucboyut_durum.setText(f"'{sorgu}' için 3D yapı veritabanından çekiliyor...")
        threading.Thread(target=self._arka_plan_3d, args=(kaynak_idx, stil_idx, sorgu), daemon=True).start()

    def _arka_plan_3d(self, kaynak_idx, stil_idx, sorgu):
        try:
            hedef_kok = os.path.join(self._aktif_deney_klasoru(), "3D_Yapilar")
            os.makedirs(hedef_kok, exist_ok=True)

            if kaynak_idx == 1:
                # AlphaFold DB sorgusu (UniProt ID -> AF-<ID>-F1-model_v4.pdb)
                uniprot_id = sorgu.upper().strip()
                af_url = f"https://alphafold.ebi.ac.uk/files/AF-{uniprot_id}-F1-model_v4.pdb"
                try:
                    with urllib.request.urlopen(af_url, timeout=20) as resp:
                        pdb_icerik = resp.read().decode("utf-8", errors="replace")
                except Exception:
                    raise ValueError(f"AlphaFold DB üzerinde '{uniprot_id}' UniProt koduna ait 3D tahmin bulunamadı. (Örn: P17181 veya P04637 deneyin)")

                pdb_dosya = os.path.join(hedef_kok, f"AF_{uniprot_id}.pdb")
                with open(pdb_dosya, "w", encoding="utf-8") as f:
                    f.write(pdb_icerik)

                baslik_satirlari = [s[10:].strip() for s in pdb_icerik.splitlines() if s.startswith("TITLE")]
                baslik = " ".join(baslik_satirlari) if baslik_satirlari else f"AlphaFold v4 Tahmini ({uniprot_id})"
                atom_sayisi = sum(1 for s in pdb_icerik.splitlines() if s.startswith("ATOM"))

                # AlphaFold B-factor sutunundaki pLDDT guven skoruna gore renklendirme (Mavi=Cok Yuksek, Turuncu=Dusuk)
                stil_js = "{cartoon: {colorfunc: function(atom) { if (atom.b >= 90) return '#0053d6'; if (atom.b >= 70) return '#65cbf3'; if (atom.b >= 50) return '#ffdb13'; return '#ff7d45'; }, arrows: true, thickness: 0.42}}}"
                if stil_idx == 1:
                    stil_js = "{stick: {radius: 0.18, colorscheme: 'Jmol'}}"
                elif stil_idx == 2:
                    stil_js = "{cartoon: {color: 'spectrum', arrows: true, thickness: 0.42}, surface: {opacity: 0.35, color: '#cbd5e1'}}"

                html_icerik = self._3dmol_html_uret(f"AlphaFold DB: {uniprot_id}", baslik, pdb_icerik, "pdb", stil_js)
                html_dosya = os.path.join(hedef_kok, f"AF_{uniprot_id}_3D.html")
                with open(html_dosya, "w", encoding="utf-8") as hf:
                    hf.write(html_icerik)

                rapor = [
                    "=== ALPHAFOLD DB 3D PROTEİN TAHMİN RAPORU ===",
                    f"UniProt Kodu   : {uniprot_id}",
                    f"Yapı Başlığı   : {baslik}",
                    f"Toplam Atom    : {atom_sayisi:,}",
                    "pLDDT Güven Renkleri (AlphaFold Standardı):",
                    "  • Koyu Mavi (>90) : Çok Yüksek Güvenilirlik",
                    "  • Açık Mavi (70-90): Yüksek Güvenilirlik",
                    "  • Sarı (50-70)     : Düşük Güvenilirlik",
                    "  • Turuncu (<50)    : Düzensiz Bölge (Disordered)",
                    f"Kaydedilen PDB : {pdb_dosya}",
                    "=" * 80,
                    "Sol tık ile 360° döndürebilir, tekerlek ile yakınlaştırabilirsiniz."
                ]
                self.kopru.ucboyut_bitti.emit("\n".join(rapor), html_dosya, "")
                return

            if kaynak_idx == 0:
                # RCSB PDB sorgusu
                pdb_id = sorgu.upper()
                if not re.match(r"^[0-9][A-Z0-9]{3}$", pdb_id):
                    arama_url = "https://search.rcsb.org/rcsbsearch/v2/query"
                    payload = json.dumps({
                        "query": {
                            "type": "terminal",
                            "service": "full_text",
                            "parameters": {"value": sorgu}
                        },
                        "return_type": "entry",
                        "request_options": {"paginate": {"start": 0, "rows": 5}}
                    }).encode("utf-8")
                    req = urllib.request.Request(arama_url, data=payload, headers={"Content-Type": "application/json"})
                    with urllib.request.urlopen(req, timeout=15) as resp:
                        veri = json.loads(resp.read().decode("utf-8"))
                    sonuclar = veri.get("result_set", [])
                    if not sonuclar:
                        raise ValueError(f"RCSB PDB üzerinde '{sorgu}' ile eşleşen 3D protein yapısı bulunamadı.")
                    pdb_id = sonuclar[0]["identifier"]

                pdb_url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
                with urllib.request.urlopen(pdb_url, timeout=20) as resp:
                    pdb_icerik = resp.read().decode("utf-8", errors="replace")

                pdb_dosya = os.path.join(hedef_kok, f"{pdb_id}.pdb")
                with open(pdb_dosya, "w", encoding="utf-8") as f:
                    f.write(pdb_icerik)

                # Baslik ve organizma bilgisi cikar
                baslik_satirlari = [s[10:].strip() for s in pdb_icerik.splitlines() if s.startswith("TITLE")]
                baslik = " ".join(baslik_satirlari) if baslik_satirlari else pdb_id
                zincirler = sorted(set(s[21] for s in pdb_icerik.splitlines() if s.startswith("ATOM") and len(s) > 21))
                atom_sayisi = sum(1 for s in pdb_icerik.splitlines() if s.startswith("ATOM"))

                stil_js = "{cartoon: {color: 'spectrum', arrows: true, thickness: 0.42}}"
                if stil_idx == 1:
                    stil_js = "{stick: {radius: 0.18, colorscheme: 'Jmol'}}"
                elif stil_idx == 2:
                    stil_js = "{cartoon: {color: 'spectrum', arrows: true, thickness: 0.42}, surface: {opacity: 0.35, color: '#cbd5e1'}}"

                html_icerik = self._3dmol_html_uret(f"RCSB PDB: {pdb_id}", baslik, pdb_icerik, "pdb", stil_js)
                html_dosya = os.path.join(hedef_kok, f"{pdb_id}_3D.html")
                with open(html_dosya, "w", encoding="utf-8") as hf:
                    hf.write(html_icerik)

                rapor = [
                    "=== RCSB PDB 3D PROTEİN YAPISI RAPORU ===",
                    f"PDB Kodu       : {pdb_id}",
                    f"Yapı Başlığı   : {baslik}",
                    f"Zincirler      : {', '.join(zincirler) if zincirler else 'Tek Zincir'}",
                    f"Toplam Atom    : {atom_sayisi:,}",
                    f"Kaydedilen PDB : {pdb_dosya}",
                    f"3D Sahne Dosya : {html_dosya}",
                    "=" * 80,
                    "Etkileşimli 3D molekül penceresi varsayılan tarayıcınızda otomatik açıldı.",
                    "Fare sol tuş ile proteini 360° döndürebilir, tekerlek ile yakınlaştırabilirsiniz."
                ]
                self.kopru.ucboyut_bitti.emit("\n".join(rapor), html_dosya, "")

            else:
                # PubChem 3D Ligand & Lipinski Rule of 5
                import pubchempy as pcp
                bilesikler = pcp.get_compounds(int(sorgu), "cid") if sorgu.isdigit() else pcp.get_compounds(sorgu, "name")
                if not bilesikler:
                    raise ValueError(f"PubChem veritabanında '{sorgu}' bileşiği bulunamadı.")

                c = bilesikler[0]
                cid = c.cid
                ad = c.iupac_name or sorgu
                formul = c.molecular_formula or "-"
                mw = float(c.molecular_weight or 0)
                xlogp = c.xlogp if c.xlogp is not None else 0.0
                hbd = c.h_bond_donor_count if c.h_bond_donor_count is not None else 0
                hba = c.h_bond_acceptor_count if c.h_bond_acceptor_count is not None else 0
                tpsa = c.tpsa if c.tpsa is not None else 0.0
                smiles = c.canonical_smiles or c.isomeric_smiles or "-"

                # Lipinski'nin 5 Kurali (Drug-likeness)
                ihlal = 0
                if mw > 500: ihlal += 1
                if xlogp > 5: ihlal += 1
                if hbd > 5: ihlal += 1
                if hba > 10: ihlal += 1
                lipinski_durum = f"UYGUN ({ihlal} ihlal — Oral ilaç benzerliği yüksek)" if ihlal <= 1 else f"SINIR DIŞI ({ihlal} ihlal)"

                # 3D SDF konformer indir (3D yoksa 2D fallback)
                try:
                    sdf_url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/SDF?record_type=3d"
                    with urllib.request.urlopen(sdf_url, timeout=15) as resp:
                        sdf_icerik = resp.read().decode("utf-8", errors="replace")
                    konformer_notu = "3D Optimize Konformer (MMFF94)"
                except Exception:
                    sdf_url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/SDF"
                    with urllib.request.urlopen(sdf_url, timeout=15) as resp:
                        sdf_icerik = resp.read().decode("utf-8", errors="replace")
                    konformer_notu = "2D Yapısal Konformer (3D konformer mevcut değil)"

                temiz_ad = re.sub(r"[^A-Za-z0-9_-]", "_", sorgu)[:30]
                sdf_dosya = os.path.join(hedef_kok, f"{temiz_ad}_CID{cid}.sdf")
                with open(sdf_dosya, "w", encoding="utf-8") as sf:
                    sf.write(sdf_icerik)

                stil_js = "{stick: {radius: 0.16, colorscheme: 'Jmol'}, sphere: {scale: 0.28, colorscheme: 'Jmol'}}"
                if stil_idx == 2:
                    stil_js = "{stick: {radius: 0.16, colorscheme: 'Jmol'}, sphere: {scale: 0.28, colorscheme: 'Jmol'}, surface: {opacity: 0.35, color: '#cbd5e1'}}"

                html_icerik = self._3dmol_html_uret(f"PubChem CID {cid}: {sorgu}", ad, sdf_icerik, "sdf", stil_js)
                html_dosya = os.path.join(hedef_kok, f"{temiz_ad}_CID{cid}_3D.html")
                with open(html_dosya, "w", encoding="utf-8") as hf:
                    hf.write(html_icerik)

                rapor = [
                    "=== PUBCHEM LİGAND & LİPİNSKİ İLAÇ BENZERLİĞİ ANALİZİ ===",
                    f"Aranan Bileşik     : {sorgu} (PubChem CID: {cid})",
                    f"IUPAC Adı          : {ad}",
                    f"Kapalı Formül      : {formul}",
                    f"Canonical SMILES   : {smiles}",
                    f"Konformer Tipi     : {konformer_notu}",
                    "-" * 80,
                    "LİPİNSKİ'NİN 5 KURALI (RULE OF 5) PARAMETRELERİ:",
                    f"  • Moleküler Ağırlık (MW <= 500 Da)   : {mw:.2f} g/mol",
                    f"  • Lipofiliklik (XLogP <= 5)          : {xlogp}",
                    f"  • H-Bağı Donör Sayısı (HBD <= 5)     : {hbd}",
                    f"  • H-Bağı Akseptör Sayısı (HBA <= 10) : {hba}",
                    f"  • Topolojik Polar Yüzey Alanı (TPSA) : {tpsa} Å²",
                    f"  • Lipinski Değerlendirmesi           : {lipinski_durum}",
                    "=" * 80,
                    f"Kaydedilen SDF Dosyası (AutoDock Vina uyumlu): {sdf_dosya}",
                    "Etkileşimli 3D molekül penceresi varsayılan tarayıcınızda otomatik açıldı."
                ]
                self.kopru.ucboyut_bitti.emit("\n".join(rapor), html_dosya, "")

        except Exception as e:
            self.kopru.ucboyut_bitti.emit("", "", str(e))

    def _3d_baslik_sinyali_yakala(self, baslik):
        if baslik == "__TOGGLE_3D_EXPAND__":
            self._3d_pencere_ici_genislet(not getattr(self, "_3d_genis_mod", False))
            self.ucboyut_tuval.page().runJavaScript("document.title = SAYFA_BASLIK;")
        elif baslik == "__3D_EXPORT_READY__":
            self.ucboyut_tuval.page().runJavaScript("document.title = SAYFA_BASLIK;")
            self.ucboyut_tuval.page().runJavaScript(
                "localStorage.getItem('__3D_EXPORT_PAYLOAD__') || ''",
                self._3d_disa_aktar_kaydet
            )

    def _3d_disa_aktar_kaydet(self, ham_json):
        if not ham_json:
            return
        try:
            import base64
            paket = json.loads(ham_json)
            tip = paket.get("tip", "txt")
            varsayilan_ad = paket.get("dosyaAdi", "cikti.txt")
            veri = paket.get("veri", "")
            hedef_klasor = os.path.join(self._aktif_deney_klasoru(), "3D_Yapilar")
            os.makedirs(hedef_klasor, exist_ok=True)
            baslangic_yol = os.path.join(hedef_klasor, varsayilan_ad)

            if tip == "png":
                kayit_yol, _ = QFileDialog.getSaveFileName(
                    self, "3D Molekül Görselini Kaydet (PNG)", baslangic_yol, "PNG Görseli (*.png)"
                )
                if not kayit_yol:
                    return
                if not kayit_yol.lower().endswith(".png"):
                    kayit_yol += ".png"
                _, b64_veri = veri.split(",", 1)
                with open(kayit_yol, "wb") as f:
                    f.write(base64.b64decode(b64_veri))
            else:
                kayit_yol, _ = QFileDialog.getSaveFileName(
                    self, "3D Moleküler Analiz Raporunu Kaydet", baslangic_yol, "Metin Raporu (*.txt);;Markdown (*.md)"
                )
                if not kayit_yol:
                    return
                with open(kayit_yol, "w", encoding="utf-8") as f:
                    f.write(veri)

            self.ucboyut_durum.setStyleSheet("color: #34d399;")
            self.ucboyut_durum.setText(f"Başarıyla dışa aktarıldı: {kayit_yol}")
        except Exception as e:
            QMessageBox.warning(self, "Dışa Aktarma Hatası", f"Dosya kaydedilemedi:\n{e}")

    def _3d_pencere_ici_genislet(self, acik):
        self._3d_genis_mod = bool(acik)
        gizle = self._3d_genis_mod
        self.sidebar.setVisible(not gizle)
        self.ust_baslik_lbl.setVisible(not gizle)
        self.aktif_rozet.setVisible(not gizle)
        self.ayar_btn.setVisible(not gizle)
        if hasattr(self, "sag_kose_widget"):
            self.sag_kose_widget.setVisible(not gizle)
        self.sekmeler.tabBar().setVisible(not gizle)
        self.ucboyut_kaynak.setVisible(not gizle)
        self.ucboyut_girdi.setVisible(not gizle)
        self.ucboyut_stil.setVisible(not gizle)
        self.ucboyut_btn.setVisible(not gizle)
        self.ucboyut_durum.setVisible(not gizle)
        self.ucboyut_rapor.setVisible(not gizle)
        for lbl in self.sekmeler.currentWidget().findChildren(QLabel):
            if lbl.text() in ("Kaynak:", "Stil:"):
                lbl.setVisible(not gizle)
        if gizle:
            self.sag_duzen.setContentsMargins(0, 0, 0, 0)
            self.sag_duzen.setSpacing(0)
            self.t4_duzen.setContentsMargins(0, 0, 0, 0)
            self.t4_duzen.setSpacing(0)
            self.sekmeler.setStyleSheet("QTabWidget::pane { border: none; margin: 0; padding: 0; }")
        else:
            self.sag_duzen.setContentsMargins(14, 10, 14, 12)
            self.sag_duzen.setSpacing(8)
            self.t4_duzen.setContentsMargins(9, 9, 9, 9)
            self.t4_duzen.setSpacing(6)
            self.sekmeler.setStyleSheet("")

    def _3d_html_yukle(self, html):
        import time, glob
        tmp_dir = tempfile.gettempdir()
        for eski in glob.glob(os.path.join(tmp_dir, "ncbi_sahne_*.html")):
            try:
                os.remove(eski)
            except Exception:
                pass
        yol = os.path.join(tmp_dir, f"ncbi_sahne_{int(time.time()*1000)}.html")
        with open(yol, "w", encoding="utf-8") as f:
            f.write(html)
        self.ucboyut_tuval.setUrl(QUrl.fromLocalFile(yol))

    def _3dmol_html_uret(self, baslik, alt_baslik, veri_metni, format_tipi, stil_js):
        veri_json = json.dumps(veri_metni)
        baslik_json = json.dumps(str(baslik))
        alt_baslik_json = json.dumps(str(alt_baslik))
        format_json = json.dumps(str(format_tipi))
        js_yol = os.path.join(_uygulama_kok_dizini(), "3Dmol-min.js")
        if not os.path.exists(js_yol) and getattr(sys, "_MEIPASS", ""):
            js_yol = os.path.join(sys._MEIPASS, "3Dmol-min.js")
        if not os.path.exists(js_yol):
            js_yol = os.path.join(HOME_DIR, "3Dmol-min.js")
        if os.path.exists(js_yol) and os.path.getsize(js_yol) > 50000:
            js_blok = "<script>" + open(js_yol, "r", encoding="utf-8", errors="replace").read() + "</script>"
        else:
            js_blok = '<script src="https://3Dmol.org/build/3Dmol-min.js"></script>'

        ayar_scripti = (
            "<script>"
            f"const SAYFA_BASLIK = {baslik_json};"
            f"const SAYFA_ALT_BASLIK = {alt_baslik_json};"
            f"const MOLEKUL_VERI = {veri_json};"
            f"const FORMAT_TIPI = {format_json};"
            f"const HAM_STIL = {stil_js};"
            "const BASLANGIC_YUZEY = Boolean(HAM_STIL && HAM_STIL.surface);"
            "const TEMEL_STIL = Object.assign({}, HAM_STIL);"
            "delete TEMEL_STIL.surface;"
            "if (Object.keys(TEMEL_STIL).length === 0) { TEMEL_STIL.cartoon = { color: 'spectrum' }; }"
            "</script>"
        )

        html_govde = r"""<!DOCTYPE html>
<html lang="tr">
<head>
<meta charset="UTF-8">
<title>3D Molekül Görünümü</title>
__JS_BLOK__
__AYAR_SCRIPTI__
<style>
  html, body {
    width: 100%; height: 100%; margin: 0; padding: 0;
    background: #101522;
    color: #f8fafc; font-family: 'Inter', system-ui, -apple-system, sans-serif; overflow: hidden;
  }
  #tuval { width: 100vw; height: 100vh; position: relative; }
  .hud-ust {
    position: absolute; top: 6px; left: 8px; right: 8px; z-index: 20;
    display: flex; flex-direction: column; gap: 6px; pointer-events: none;
  }
  .ust-satir {
    display: flex; justify-content: space-between; align-items: flex-start; gap: 8px;
  }
  .hud-baslik {
    background: rgba(18, 24, 38, 0.86); backdrop-filter: blur(10px);
    border: 1px solid rgba(148, 163, 184, 0.20); border-radius: 8px;
    padding: 4px 10px; pointer-events: auto; max-width: 28%;
  }
  .hud-baslik strong { color: #60a5fa; font-size: 11.5px; }
  .hud-baslik span { display: block; color: #94a3b8; font-size: 10px; white-space: nowrap; overflow: hidden; text-overflow: ellipsis; }
  .sag-arac-sarici {
    display: flex; align-items: center; gap: 5px; pointer-events: auto;
    justify-content: flex-end; flex-wrap: wrap;
  }
  .hud-butonlar { display: none; gap: 5px; pointer-events: auto; flex-wrap: wrap; justify-content: flex-end; }
  .hud-butonlar.acik { display: flex; }
  .btn-cam {
    background: rgba(18, 24, 38, 0.88); backdrop-filter: blur(10px);
    border: 1px solid rgba(148, 163, 184, 0.24); color: #e2e8f0;
    padding: 5px 8px; border-radius: 7px; font-size: 11px; font-weight: 600;
    cursor: pointer; transition: all 0.15s ease;
  }
  .btn-cam:hover { background: rgba(59, 130, 246, 0.25); border-color: #60a5fa; color: #fff; }
  .btn-cam.aktif-mod { background: rgba(16, 185, 129, 0.22); border-color: #34d399; color: #a7f3d0; }
  #diziSeridi {
    background: rgba(15, 20, 32, 0.86); backdrop-filter: blur(10px);
    border: 1px solid rgba(148, 163, 184, 0.18); border-radius: 8px;
    padding: 5px 10px; pointer-events: auto;
    display: flex; align-items: center; gap: 2px;
    overflow-x: auto; white-space: nowrap; scrollbar-width: thin;
  }
  #diziSeridi::-webkit-scrollbar { height: 4px; }
  #diziSeridi::-webkit-scrollbar-thumb { background: #334155; border-radius: 4px; }
  .term-etiket {
    font-size: 10px; font-weight: 700; padding: 2px 6px; border-radius: 4px;
    background: rgba(59, 130, 246, 0.2); color: #93c5fd; margin: 0 4px;
  }
  .aa-harf {
    display: inline-flex; flex-direction: column; align-items: center;
    min-width: 16px; padding: 2px 3px; border-radius: 4px;
    font-family: 'Consolas', 'Ubuntu Mono', monospace; font-size: 12px; font-weight: 700;
    cursor: pointer; color: #cbd5e1; transition: background 0.12s;
  }
  .aa-harf:hover, .aa-harf.hover-onizleme { background: rgba(255, 255, 255, 0.22); color: #fff; }
  .aa-harf.komsu { background: rgba(56, 189, 248, 0.18); color: #7dd3fc; }
  .aa-harf.hbag-partner { background: rgba(232, 121, 249, 0.24); color: #f0abfc; border-bottom: 2px solid #e879f9; }
  .aa-harf.cep-rezidu { background: rgba(52, 211, 153, 0.22); color: #6ee7b7; border-bottom: 2px solid #10b981; }
  .aa-harf.aktif { background: #d97706; color: #fff; box-shadow: 0 0 8px rgba(217, 119, 6, 0.75); }
  .aa-no { font-size: 8px; color: #64748b; font-weight: 400; }

  .yan-panel {
    position: absolute; top: 106px; right: 12px; width: 350px; max-height: calc(100vh - 165px);
    overflow-y: auto; z-index: 25;
    background: rgba(15, 23, 42, 0.95); backdrop-filter: blur(14px);
    border: 1px solid rgba(96, 165, 250, 0.35); border-radius: 10px;
    padding: 12px 14px; display: none; flex-direction: column; gap: 10px;
    box-shadow: 0 12px 32px rgba(0, 0, 0, 0.6);
  }
  .yan-panel h4 { margin: 0; font-size: 13px; color: #60a5fa; display: flex; justify-content: space-between; align-items: center; }
  .yan-panel label { font-size: 11px; color: #94a3b8; display: block; margin-bottom: 3px; }
  .yan-panel textarea, .yan-panel input, .yan-panel select {
    width: 100%; box-sizing: border-box; background: #0f172a; color: #f8fafc;
    border: 1px solid #334155; border-radius: 6px; padding: 6px 8px;
    font-family: 'Consolas', 'Ubuntu Mono', monospace; font-size: 11.5px;
  }
  .pcr-sonuc-kutu {
    background: rgba(30, 41, 59, 0.85); border: 1px solid #334155;
    border-radius: 7px; padding: 8px 10px; font-size: 11px; line-height: 1.55;
  }
  .pcr-sonuc-kutu code {
    display: block; background: #090d16; padding: 4px 6px; border-radius: 4px;
    color: #38bdf8; margin: 3px 0; word-break: break-all; font-size: 11px;
  }
  #bilgi_kutusu {
    position: absolute; bottom: 12px; left: 12px; right: 12px; z-index: 20;
    background: rgba(15, 20, 32, 0.92); backdrop-filter: blur(12px);
    border: 1px solid rgba(96, 165, 250, 0.30); border-radius: 8px;
    padding: 8px 14px; font-size: 12px; display: flex; justify-content: space-between; align-items: center;
    pointer-events: none;
  }
  #bilgi_kutusu .sol { color: #e2e8f0; }
  #bilgi_kutusu .sag { color: #94a3b8; font-size: 11px; }

  .sag-arac-sarici {
    position: relative;
    display: flex;
    flex-direction: column;
    align-items: flex-end;
    gap: 6px;
  }
  #hudButonlarKutu.dikey-dock {
    display: none;
    flex-direction: column;
    gap: 6px;
    width: 196px;
    max-height: calc(100vh - 125px);
    overflow-y: auto;
    padding: 8px;
    background: rgba(15, 23, 42, 0.90);
    backdrop-filter: blur(8px);
    border: 1px solid rgba(96, 165, 250, 0.35);
    border-radius: 10px;
    box-shadow: 0 10px 28px rgba(0, 0, 0, 0.55);
    margin-top: 2px;
  }
  #hudButonlarKutu.dikey-dock.acik {
    display: flex;
  }
  .dock-grup {
    display: flex;
    flex-direction: column;
    gap: 4px;
    padding-bottom: 6px;
    border-bottom: 1px solid rgba(148, 163, 184, 0.16);
  }
  .dock-grup:last-child {
    border-bottom: none;
    padding-bottom: 0;
  }
  .dock-baslik {
    font-size: 10px;
    font-weight: 700;
    letter-spacing: 0.08em;
    text-transform: uppercase;
    color: #64748b;
    padding: 0 2px 2px 2px;
  }
  #hudButonlarKutu.dikey-dock .btn-cam,
  #hudButonlarKutu.dikey-dock select.btn-cam {
    width: 100%;
    text-align: left;
    padding: 5px 9px;
    font-size: 11.5px;
    border-radius: 6px;
    justify-content: flex-start;
  }
  #btnMenuAcKapa {
    font-weight: 600;
    padding: 5px 12px;
    border-radius: 7px;
    background: rgba(15, 23, 42, 0.92);
  }
</style>
</head>
<body>
<div id="tuval"></div>
<input type="file" id="pdbDosyaSec" accept=".pdb,.ent,.cif" style="display:none;" />

<div class="hud-ust">
  <div id="diziSeridi" style="display:none; padding: 3px 8px;"></div>
  <div class="ust-satir">
    <div class="hud-baslik">
      <strong id="hudBaslikMetin"></strong>
      <span id="hudAltBaslikMetin"></span>
    </div>
    <div class="sag-arac-sarici">
      <button class="btn-cam" id="btnMenuAcKapa" style="border-color:#60a5fa; color:#93c5fd;" title="Araç Çekmecesini Aç/Kapat">⚙ Araçlar ▾</button>
      <div class="dikey-dock" id="hudButonlarKutu">
        <div class="dock-grup">
          <div class="dock-baslik">Görünüm</div>
          <select class="btn-cam" id="zincirSecici" style="border-color:#fbbf24; color:#fef3c7; background:rgba(15,23,42,0.92); cursor:pointer;" title="Belirli Bir Protein Zincirini İzole Et">
            <option value="ALL">Tüm Zincirler</option>
          </select>
          <button class="btn-cam" id="btnTumAtomlar" style="border-color:#fbbf24; color:#fef3c7;" title="Tüm proteini ve ligandı tam atomik (stick) yapıda göster">⚛ Tüm Atomlar</button>
          <button class="btn-cam" id="btnSurf">🧊 Yüzey</button>
          <button class="btn-cam" id="btnAtomEtiket">🏷 Atom Adları</button>
          <button class="btn-cam" id="btnSuGizle" style="border-color:#38bdf8; color:#bae6fd;" title="Kristalografik Su Moleküllerini (HOH) Gizle/Göster">💧 Su: Açık</button>
          <button class="btn-cam" id="btnOk">➡ N→C Oku</button>
        </div>
        <div class="dock-grup">
          <div class="dock-baslik">Analiz</div>
          <button class="btn-cam" id="btnLigand" style="border-color:#34d399; color:#a7f3d0;">🎯 Ligand Cebi</button>
          <button class="btn-cam" id="btnHBag" style="border-color:#e879f9; color:#f5d0fe;">🔗 H-Bağları</button>
          <button class="btn-cam" id="btnRmsd" style="border-color:#fb923c; color:#fed7aa;">📐 Yapı Kıyasla (RMSD)</button>
          <button class="btn-cam" id="btnPcr" style="border-color:#38bdf8; color:#bae6fd;">🧬 Primer / PCR</button>
        </div>
        <div class="dock-grup">
          <div class="dock-baslik">Kamera</div>
          <button class="btn-cam" id="btnSpin">🔄 Döndür</button>
          <button class="btn-cam" id="btnReset">↺ Sıfırla</button>
        </div>
        <div class="dock-grup">
          <div class="dock-baslik">Dışa Aktar</div>
          <button class="btn-cam" id="btnPngKaydet" style="border-color:#38bdf8; color:#e0f2fe;" title="3D Sahneyi Yüksek Çözünürlüklü PNG Olarak Kaydet">🖼 PNG Kaydet</button>
          <button class="btn-cam" id="btnRaporIndir" style="border-color:#a78bfa; color:#ede9fe;" title="H-Bağları, Aktif Cep ve Yapı Analizini Rapor Olarak Kaydet">📄 Rapor Çıktısı</button>
        </div>
      </div>
    </div>
  </div>
</div>

<!-- Ligand / Aktif Cep Paneli -->
<div class="yan-panel" id="panelLigand">
  <h4><span>Ligand & Bağlanma Cebi (4.5 Å)</span><button class="btn-cam" id="kapatLigand">✕</button></h4>
  <div>
    <label>Yapıdaki Ligand / Kofaktörler (HETATM):</label>
    <select id="ligandSecici"></select>
  </div>
  <div class="pcr-sonuc-kutu" id="ligandBilgiKutu">Ligand seçildiğinde aktif cep rezidüleri ve H-bağları listelenir.</div>
</div>

<!-- Primer Tasarimi & In-Silico PCR Paneli -->
<div class="yan-panel" id="panelPcr">
  <h4><span>Primer Tasarımı & In-Silico PCR</span><button class="btn-cam" id="kapatPcr">✕</button></h4>
  <div>
    <label>Hedef DNA Kalıp Dizisi (5' → 3', min 60 bç):</label>
    <textarea id="dnaGirdi" rows="4" placeholder="ATGCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG..."></textarea>
  </div>
  <div style="display:flex; gap:6px;">
    <div style="flex:1;"><label>Primer Uzunluğu (bç)</label><input type="number" id="primerUzunluk" value="20" min="16" max="30" /></div>
    <div style="flex:1;"><label>Hedef Amplikon (bç)</label><input type="number" id="hedefAmplikon" value="250" min="60" max="2000" /></div>
  </div>
  <button class="btn-cam" id="btnPrimerHesapla" style="background:rgba(59,130,246,0.3); border-color:#60a5fa; text-align:center;">Primer Çifti Tasarla & Tm Hesapla</button>
  <div class="pcr-sonuc-kutu" id="pcrSonucAlani">Dizi girip hesapla butonuna basın.</div>
</div>

<div id="bilgi_kutusu" style="display:none; right:148px;">
  <div class="sol" id="bilgiSol"></div>
</div>
<button class="btn-cam" id="btnTamEkran" style="position:fixed; bottom:14px; right:14px; z-index:25; width:36px; height:36px; padding:0; display:flex; align-items:center; justify-content:center; font-size:17px; border-color:#60a5fa; color:#e0f2fe; background:rgba(15, 23, 42, 0.88); box-shadow:0 4px 14px rgba(0,0,0,0.4);" title="3D Alanı Genişlet / Küçült">⛶</button>

<script>
  const AA_ADLARI = {
    "ALA": ["A", "Alanin (Apolar)"], "ARG": ["R", "Arjinin (Bazik +)"], "ASN": ["N", "Asparajin (Polar)"],
    "ASP": ["D", "Aspartat (Asidik -)"], "CYS": ["C", "Sistein (Polar)"], "GLN": ["Q", "Glutamin (Polar)"],
    "GLU": ["E", "Glutamat (Asidik -)"], "GLY": ["G", "Glisin (Özel)"], "HIS": ["H", "Histidin (Bazik +)"],
    "ILE": ["I", "İzolösin (Apolar)"], "LEU": ["L", "Lösin (Apolar)"], "LYS": ["K", "Lizin (Bazik +)"],
    "MET": ["M", "Metiyonin (Apolar)"], "PHE": ["F", "Fenilalanin (Aromatik)"], "PRO": ["P", "Prolin (Özel)"],
    "SER": ["S", "Serin (Polar)"], "THR": ["T", "Treonin (Polar)"], "TRP": ["W", "Triptofan (Aromatik)"],
    "TYR": ["Y", "Tirozin (Aromatik)"], "VAL": ["V", "Valin (Apolar)"]
  };

  window.addEventListener("load", function() {
    document.title = SAYFA_BASLIK;
    document.getElementById("hudBaslikMetin").textContent = SAYFA_BASLIK;
    document.getElementById("hudAltBaslikMetin").textContent = SAYFA_ALT_BASLIK;

    let el = document.getElementById("tuval");
    let bilgiKutusu = document.getElementById("bilgi_kutusu");
    let bilgiSol = document.getElementById("bilgiSol");
    function gosterAnalizBilgi(htmlMetin) {
      bilgiSol.innerHTML = htmlMetin;
      bilgiKutusu.style.display = "flex";
    }
    let diziSeridi = document.getElementById("diziSeridi");
    // Fare tusu basili degilken 3Dmol'un surukleme/dondurme yapmasini engelleyen koruma
    el.addEventListener("mousemove", function(e) {
      if (e.buttons === 0 && viewer && typeof viewer.isDragging !== "undefined") {
        viewer.isDragging = false;
      }
    }, true);
    window.addEventListener("mouseup", function() {
      if (viewer && typeof viewer.isDragging !== "undefined") {
        viewer.isDragging = false;
      }
    }, true);
    el.addEventListener("mouseleave", function() {
      if (viewer && typeof viewer.isDragging !== "undefined") {
        viewer.isDragging = false;
      }
    }, true);

    let viewer = $3Dmol.createViewer(el, {
      backgroundColor: "#101522",
      antialias: true,
      outline: true,
      hoverDuration: 60
    });

    let model = viewer.addModel(MOLEKUL_VERI, FORMAT_TIPI);
    viewer.setStyle({ model: 0 }, TEMEL_STIL);
    if (BASLANGIC_YUZEY) {
      viewer.addSurface($3Dmol.SurfaceType.VDW, { opacity: 0.32, color: "#cbd5e1" });
    }

    let tumAtomlar = model.selectedAtoms({});
    let caAtomlar = model.selectedAtoms({ atom: "CA" });
    let reziduler = [];
    let gorulenResi = new Set();
    for (let a of caAtomlar) {
      let anahtar = `${a.chain}_${a.resi}`;
      if (!gorulenResi.has(anahtar)) {
        gorulenResi.add(anahtar);
        reziduler.push(a);
      }
    }

    // 1. Ligandlari (HETATM - su haric) tespit et
    let ligandMap = new Map();
    for (let a of tumAtomlar) {
      if (a.hetflag && a.resn !== "HOH" && a.resn !== "WAT" && a.resn !== "SO4" && a.resn !== "GOL") {
        let key = `${a.resn}|${a.chain}|${a.resi}`;
        if (!ligandMap.has(key)) {
          ligandMap.set(key, { resn: a.resn, chain: a.chain, resi: a.resi, atomlar: [] });
        }
        ligandMap.get(key).atomlar.push(a);
      }
    }
    let ligandListesi = Array.from(ligandMap.values());
    let ligandSecici = document.getElementById("ligandSecici");
    if (ligandListesi.length === 0) {
      ligandSecici.innerHTML = '<option value="">Bu yapıda HETATM ligand bulunamadı</option>';
    } else {
      ligandSecici.innerHTML = ligandListesi.map((l, idx) =>
        `<option value="${idx}">${l.resn} (Zincir ${l.chain}, No: ${l.resi} — ${l.atomlar.length} atom)</option>`
      ).join("");
    }

    let okSekli = null, nEtiket = null, cEtiket = null;
    let okGorunur = true;
    let atomEtiketleriAcik = false;
    let hBaglariAcik = true;
    let aktifEtiketler = [];
    let hBagSekilleri = [];
    let hoverEtiket = null;
    let sonSecim = null;
    let aktifPartnerler = [];
    let ikinciModel = null;

    function temizleEtiketler() {
      for (let lbl of aktifEtiketler) {
        try { viewer.removeLabel(lbl); } catch(e) {}
      }
      aktifEtiketler = [];
    }

    function temizleHBaglari() {
      for (let s of hBagSekilleri) {
        try { viewer.removeShape(s); } catch(e) {}
      }
      hBagSekilleri = [];
    }

    function temizleHover() {
      if (hoverEtiket) {
        try { viewer.removeLabel(hoverEtiket); } catch(e) {}
        hoverEtiket = null;
      }
      document.querySelectorAll(".aa-harf").forEach(x => x.classList.remove("hover-onizleme"));
      el.style.cursor = "grab";
    }

    function ncOkCiz() {
      if (reziduler.length < 2) return;
      let ilk = reziduler[0];
      let son = reziduler[reziduler.length - 1];
      okSekli = viewer.addArrow({
        start: { x: ilk.x, y: ilk.y, z: ilk.z },
        end: { x: son.x, y: son.y, z: son.z },
        radius: 0.35, radiusRatio: 2.6, mid: 0.85,
        color: "#38bdf8", alpha: 0.65
      });
      nEtiket = viewer.addLabel("N-Ucu", {
        position: { x: ilk.x, y: ilk.y, z: ilk.z },
        backgroundColor: "#1d4ed8", borderColor: "#93c5fd", borderThickness: 1,
        fontColor: "#ffffff", fontSize: 10, inFront: true
      });
      cEtiket = viewer.addLabel("C-Ucu →", {
        position: { x: son.x, y: son.y, z: son.z },
        backgroundColor: "#b91c1c", borderColor: "#fca5a5", borderThickness: 1,
        fontColor: "#ffffff", fontSize: 10, inFront: true
      });
    }

    let aktifZincir = "ALL";
    let suGizli = false;

    function diziSeridiGuncelle(filtreZincir) {
      let hedefRez = filtreZincir === "ALL" ? reziduler : reziduler.filter(r => r.chain === filtreZincir);
      if (hedefRez.length >= 2) {
        diziSeridi.style.display = "flex";
        let htmlParca = [`<span class="term-etiket">${filtreZincir === "ALL" ? "N →" : "Zincir " + filtreZincir + " : N →"}</span>`];
        for (let r of hedefRez) {
          let harf = (AA_ADLARI[r.resn] && AA_ADLARI[r.resn][0]) || "?";
          htmlParca.push(`<span class="aa-harf" id="seq_${r.chain}_${r.resi}" data-chain="${r.chain}" data-resi="${r.resi}" title="${r.resn} ${r.resi} (Zincir ${r.chain})"><span class="aa-no">${r.resi % 10 === 0 ? r.resi : "&nbsp;"}</span>${harf}</span>`);
        }
        htmlParca.push('<span class="term-etiket">→ C</span>');
        diziSeridi.innerHTML = htmlParca.join("");
      } else {
        diziSeridi.style.display = "none";
      }
    }

    function zincirVeSuStiliUygula(odaklan) {
      viewer.setStyle({ model: 0 }, {});
      let secici = aktifZincir === "ALL" ? { model: 0 } : { model: 0, chain: aktifZincir };
      viewer.setStyle(secici, TEMEL_STIL);
      if (suGizli) {
        viewer.setStyle({ model: 0, resn: ["HOH", "WAT"] }, {});
      }
      if (yuzeyAcik) {
        viewer.removeAllSurfaces();
        viewer.addSurface($3Dmol.SurfaceType.VDW, { opacity: 0.30, color: "#cbd5e1" }, secici);
      }
      diziSeridiGuncelle(aktifZincir);
      if (odaklan) {
        viewer.zoomTo(secici, 400);
      }
      viewer.render();
    }

    let benzersizZincirler = [...new Set(tumAtomlar.map(a => a.chain).filter(c => c && c.trim() !== ""))].sort();
    let zincirSeciciEl = document.getElementById("zincirSecici");
    if (zincirSeciciEl) {
      zincirSeciciEl.innerHTML = `<option value="ALL">Tüm Zincirler (${benzersizZincirler.length || 1})</option>`;
      for (let z of benzersizZincirler) {
        let zAtomSayi = tumAtomlar.filter(a => a.chain === z).length;
        let opt = document.createElement("option");
        opt.value = z;
        opt.textContent = `Zincir ${z} (${zAtomSayi} atom)`;
        zincirSeciciEl.appendChild(opt);
      }
      zincirSeciciEl.onchange = function() {
        aktifZincir = this.value;
        sonSecim = null;
        aktifPartnerler = [];
        temizleHover();
        temizleHBaglari();
        temizleEtiketler();
        zincirVeSuStiliUygula(true);
        if (aktifZincir !== "ALL") {
          gosterAnalizBilgi(`<strong style="color:#fbbf24;">Zincir ${aktifZincir} İzole Edildi</strong> • Diğer zincirler gizlendi`);
        } else {
          bilgiSol.innerHTML = "";
          bilgiKutusu.style.display = "none";
        }
      };
    }

    let btnSuGizle = document.getElementById("btnSuGizle");
    if (btnSuGizle) {
      btnSuGizle.onclick = function() {
        suGizli = !suGizli;
        this.textContent = suGizli ? "Su: Gizli" : "Su: Açık";
        this.style.borderColor = suGizli ? "#60a5fa" : "#38bdf8";
        zincirVeSuStiliUygula(false);
      };
    }

    if (reziduler.length >= 2) {
      ncOkCiz();
      diziSeridiGuncelle("ALL");
    }

    let donuyor = false;
    let yuzeyAcik = BASLANGIC_YUZEY;
    if (yuzeyAcik) {
      let bSurf = document.getElementById("btnSurf");
      if (bSurf) bSurf.style.borderColor = "#60a5fa";
    }

    function renkFonksiyonu(karbonRengi) {
      return function(atom) {
        if (atom.elem === "N") return "#3b82f6";
        if (atom.elem === "O") return "#ef4444";
        if (atom.elem === "S") return "#eab308";
        return karbonRengi;
      };
    }

    function cizUcluAtomlar(chain, resi) {
      let saydamStil = JSON.parse(JSON.stringify(TEMEL_STIL));
      if (saydamStil.cartoon) {
        saydamStil.cartoon.opacity = 0.14;
        if (TEMEL_STIL.cartoon && typeof TEMEL_STIL.cartoon.colorfunc === "function") {
          saydamStil.cartoon.colorfunc = TEMEL_STIL.cartoon.colorfunc;
        }
      }
      viewer.setStyle({ model: 0 }, saydamStil);

      viewer.addStyle({ model: 0, chain: chain, resi: resi - 1 }, {
        stick: { radius: 0.16, colorfunc: renkFonksiyonu("#38bdf8") },
        sphere: { scale: 0.24, colorfunc: renkFonksiyonu("#38bdf8") }
      });
      viewer.addStyle({ model: 0, chain: chain, resi: resi }, {
        stick: { radius: 0.23, colorfunc: renkFonksiyonu("#fbbf24") },
        sphere: { scale: 0.32, colorfunc: renkFonksiyonu("#fbbf24") }
      });
      viewer.addStyle({ model: 0, chain: chain, resi: resi + 1 }, {
        stick: { radius: 0.16, colorfunc: renkFonksiyonu("#34d399") },
        sphere: { scale: 0.24, colorfunc: renkFonksiyonu("#34d399") }
      });

      if (hBaglariAcik && aktifPartnerler.length > 0) {
        for (let prt of aktifPartnerler) {
          viewer.addStyle({ model: 0, chain: prt.chain, resi: prt.resi }, {
            stick: { radius: 0.19, colorfunc: renkFonksiyonu("#e879f9") },
            sphere: { scale: 0.27, colorfunc: renkFonksiyonu("#e879f9") }
          });
        }
      }
    }

    function hesaplaHBaglari(chain, resi) {
      let hedefAtomlar = model.selectedAtoms({ chain: chain, resi: resi }).filter(a => a.elem === "N" || a.elem === "O");
      let adayAtomlar = tumAtomlar.filter(a => {
        if (a.elem !== "N" && a.elem !== "O") return false;
        if (a.resn === "HOH" || a.resn === "WAT") return false;
        if (a.chain === chain && Math.abs(a.resi - resi) <= 2) return false;
        return true;
      });

      let enIyiBagMap = new Map();
      for (let h of hedefAtomlar) {
        for (let b of adayAtomlar) {
          let dx = h.x - b.x, dy = h.y - b.y, dz = h.z - b.z;
          let d2 = dx*dx + dy*dy + dz*dz;
          if (d2 >= 4.84 && d2 <= 10.24) {
            let mesafe = Math.sqrt(d2);
            let rKey = `${b.chain}_${b.resi}`;
            if (!enIyiBagMap.has(rKey) || mesafe < enIyiBagMap.get(rKey).mesafe) {
              enIyiBagMap.set(rKey, { kaynak: h, hedef: b, mesafe: mesafe });
            }
          }
        }
      }
      return Array.from(enIyiBagMap.values());
    }

    function analizEtHBaglari(chain, resi) {
      temizleHBaglari();
      aktifPartnerler = [];
      let bulunanBaglar = [];
      if (!hBaglariAcik) return bulunanBaglar;

      let partnerSet = new Set();
      for (let bag of hesaplaHBaglari(chain, resi)) {
        let h = bag.kaynak, b = bag.hedef, mesafe = bag.mesafe;
        bulunanBaglar.push(bag);

        hBagSekilleri.push(viewer.addCylinder({
          start: { x: h.x, y: h.y, z: h.z },
          end: { x: b.x, y: b.y, z: b.z },
          radius: 0.085,
          color: "#e879f9",
          dashed: true,
          dashLength: 0.25,
          gapLength: 0.18
        }));

        aktifEtiketler.push(viewer.addLabel(`${mesafe.toFixed(2)} Å`, {
          position: { x: (h.x + b.x)/2, y: (h.y + b.y)/2, z: (h.z + b.z)/2 },
          backgroundColor: "rgba(112, 26, 117, 0.92)",
          borderColor: "#f0abfc",
          borderThickness: 1,
          fontColor: "#fdf4ff",
          fontSize: 9.5,
          inFront: true
        }));

        let pKey = `${b.chain}_${b.resi}`;
        if (!partnerSet.has(pKey)) {
          partnerSet.add(pKey);
          aktifPartnerler.push({ chain: b.chain, resi: b.resi, resn: b.resn });
          let pEl = document.getElementById(`seq_${b.chain}_${b.resi}`);
          if (pEl) pEl.classList.add("hbag-partner");
        }
      }
      return bulunanBaglar;
    }

    function odaklaLigandCebi(idx) {
      if (ligandListesi.length === 0) return;
      let lig = ligandListesi[idx];
      sonSecim = null;
      aktifPartnerler = [];
      temizleHover();
      temizleEtiketler();
      temizleHBaglari();
      document.querySelectorAll(".aa-harf").forEach(el => el.classList.remove("aktif", "komsu", "hbag-partner", "cep-rezidu"));

      let saydamStil = JSON.parse(JSON.stringify(TEMEL_STIL));
      if (saydamStil.cartoon) saydamStil.cartoon.opacity = 0.15;
      viewer.setStyle({ model: 0 }, saydamStil);

      // Ligandi parlak yesil ball-and-stick ciz
      viewer.addStyle({ model: 0, chain: lig.chain, resi: lig.resi }, {
        stick: { radius: 0.26, colorfunc: renkFonksiyonu("#10b981") },
        sphere: { scale: 0.36, colorfunc: renkFonksiyonu("#10b981") }
      });

      let merkez = lig.atomlar[0];
      aktifEtiketler.push(viewer.addLabel(`${lig.resn} (${lig.chain}:${lig.resi})`, {
        position: { x: merkez.x, y: merkez.y + 1.1, z: merkez.z },
        backgroundColor: "rgba(6, 95, 70, 0.72)", borderColor: "#34d399", borderThickness: 0.8,
        fontColor: "#a7f3d0", fontSize: 9.5, inFront: true
      }));

      // 4.5 A yaricapindaki cep amino asitlerini, H-baglarini (<= 3.5 A) ve hidrofobik temaslari (<= 4.0 A) bul
      let cepMap = new Map();
      let ligHBagMap = new Map();
      let ligHidrofobikMap = new Map();
      for (let la of lig.atomlar) {
        for (let pa of tumAtomlar) {
          if (pa.hetflag) continue;
          let dx = la.x - pa.x, dy = la.y - pa.y, dz = la.z - pa.z;
          let d2 = dx*dx + dy*dy + dz*dz;
          if (d2 <= 20.25) { // 4.5 A
            let d = Math.sqrt(d2);
            let k = `${pa.chain}_${pa.resi}`;
            if (!cepMap.has(k) || d < cepMap.get(k).minMesafe) {
              cepMap.set(k, { chain: pa.chain, resi: pa.resi, resn: pa.resn, minMesafe: d });
            }
            if ((la.elem === "N" || la.elem === "O") && (pa.elem === "N" || pa.elem === "O") && d >= 2.2 && d <= 3.5) {
              if (!ligHBagMap.has(k) || d < ligHBagMap.get(k).d) {
                ligHBagMap.set(k, { la: la, pa: pa, d: d });
              }
            } else if (la.elem === "C" && pa.elem === "C" && d >= 2.8 && d <= 4.0) {
              if (!ligHidrofobikMap.has(k) || d < ligHidrofobikMap.get(k).d) {
                ligHidrofobikMap.set(k, { la: la, pa: pa, d: d });
              }
            }
          }
        }
      }
      let hBagSayisi = ligHBagMap.size;
      for (let item of ligHBagMap.values()) {
        let la = item.la, pa = item.pa, d = item.d;
        hBagSekilleri.push(viewer.addCylinder({
          start: { x: la.x, y: la.y, z: la.z }, end: { x: pa.x, y: pa.y, z: pa.z },
          radius: 0.07, color: "#e879f9", dashed: true, dashLength: 0.22, gapLength: 0.15
        }));
        aktifEtiketler.push(viewer.addLabel(`${d.toFixed(1)}Å`, {
          position: { x: (la.x+pa.x)/2, y: (la.y+pa.y)/2, z: (la.z+pa.z)/2 },
          backgroundOpacity: 0.45, backgroundColor: "#4a044e", borderThickness: 0,
          fontColor: "#f5d0fe", fontSize: 8.5, inFront: true
        }));
      }
      for (let [k, item] of ligHidrofobikMap.entries()) {
        if (ligHBagMap.has(k)) continue;
        let la = item.la, pa = item.pa, d = item.d;
        hBagSekilleri.push(viewer.addCylinder({
          start: { x: la.x, y: la.y, z: la.z }, end: { x: pa.x, y: pa.y, z: pa.z },
          radius: 0.045, color: "#38bdf8", dashed: true, dashLength: 0.16, gapLength: 0.18
        }));
      }

      let cepListesi = Array.from(cepMap.values()).sort((a, b) => a.minMesafe - b.minMesafe);
      for (let cr of cepListesi) {
        viewer.addStyle({ model: 0, chain: cr.chain, resi: cr.resi }, {
          stick: { radius: 0.17, colorfunc: renkFonksiyonu("#38bdf8") },
          sphere: { scale: 0.22, colorfunc: renkFonksiyonu("#38bdf8") }
        });
        let ca = model.selectedAtoms({ chain: cr.chain, resi: cr.resi, atom: "CA" })[0];
        if (ca) {
          aktifEtiketler.push(viewer.addLabel(`${cr.resn} ${cr.resi}`, {
            position: { x: ca.x, y: ca.y + 1.2, z: ca.z },
            backgroundColor: "rgba(15, 23, 42, 0.88)", borderColor: "#38bdf8", borderThickness: 1,
            fontColor: "#e0f2fe", fontSize: 9.5, inFront: true
          }));
        }
        let sEl = document.getElementById(`seq_${cr.chain}_${cr.resi}`);
        if (sEl) sEl.classList.add("cep-rezidu");
      }

      document.getElementById("ligandBilgiKutu").innerHTML =
        `<strong>${lig.resn}</strong> çevresinde <strong>${cepListesi.length} cep rezidüsü</strong> ve <strong>${hBagSayisi} H-bağı</strong> bulundu:<br>` +
        `<span style="color:#7dd3fc;">${cepListesi.map(c => `${c.resn}${c.resi} (${c.minMesafe.toFixed(1)}Å)`).join(", ")}</span>`;

      gosterAnalizBilgi( `<strong style="color:#34d399;">Ligand Cebi (${lig.resn})</strong> • 4.5 Å içinde <strong>${cepListesi.length} amino asit</strong> • <strong>${hBagSayisi} H-bağı</strong>`);
      viewer.zoomTo({ model: 0, chain: lig.chain, resi: lig.resi }, 450);
      viewer.zoom(0.55);
      viewer.render();
    }

    // MODUL 2: Kabsch Algoritmasi ile Iki Yapiyi Ust Uste Cakistirma ve RMSD Hesabi
    function kabschHizalaVeRmsd(m1, m2) {
      let ca1 = m1.selectedAtoms({ atom: "CA" });
      let ca2 = m2.selectedAtoms({ atom: "CA" });
      let n = Math.min(ca1.length, ca2.length);
      if (n < 3) return null;

      let c1 = [0, 0, 0], c2 = [0, 0, 0];
      for (let i = 0; i < n; i++) {
        c1[0] += ca1[i].x; c1[1] += ca1[i].y; c1[2] += ca1[i].z;
        c2[0] += ca2[i].x; c2[1] += ca2[i].y; c2[2] += ca2[i].z;
      }
      c1 = c1.map(v => v / n);
      c2 = c2.map(v => v / n);

      // Kovaryans matrisi H = P^T * Q
      let H = [[0,0,0],[0,0,0],[0,0,0]];
      for (let i = 0; i < n; i++) {
        let p = [ca1[i].x - c1[0], ca1[i].y - c1[1], ca1[i].z - c1[2]];
        let q = [ca2[i].x - c2[0], ca2[i].y - c2[1], ca2[i].z - c2[2]];
        for (let r = 0; r < 3; r++) {
          for (let c = 0; c < 3; c++) H[r][c] += q[r] * p[c];
        }
      }

      // Basit iteratif ortogonalizasyon (Kabsch rotasyon matrisi R)
      let R = [[1,0,0],[0,1,0],[0,0,1]];
      for (let iter = 0; iter < 40; iter++) {
        for (let a = 0; a < 3; a++) {
          let b = (a + 1) % 3;
          let num = 2 * (R[a][0]*H[b][0] + R[a][1]*H[b][1] + R[a][2]*H[b][2] - (R[b][0]*H[a][0] + R[b][1]*H[a][1] + R[b][2]*H[a][2]));
          let den = (R[a][0]*H[a][0] + R[a][1]*H[a][1] + R[a][2]*H[a][2] + R[b][0]*H[b][0] + R[b][1]*H[b][1] + R[b][2]*H[b][2]);
          let theta = 0.5 * Math.atan2(num, den + 1e-12);
          let cs = Math.cos(theta), sn = Math.sin(theta);
          for (let k = 0; k < 3; k++) {
            let ra = R[a][k], rb = R[b][k];
            R[a][k] = cs * ra - sn * rb;
            R[b][k] = sn * ra + cs * rb;
          }
        }
      }

      // Tum m2 atomlarini merkezle, dondur ve c1 merkezine tasi
      let tum2 = m2.selectedAtoms({});
      for (let a of tum2) {
        let x = a.x - c2[0], y = a.y - c2[1], z = a.z - c2[2];
        a.x = R[0][0]*x + R[0][1]*y + R[0][2]*z + c1[0];
        a.y = R[1][0]*x + R[1][1]*y + R[1][2]*z + c1[1];
        a.z = R[2][0]*x + R[2][1]*y + R[2][2]*z + c1[2];
      }

      let toplamKare = 0;
      for (let i = 0; i < n; i++) {
        let dx = ca1[i].x - ca2[i].x, dy = ca1[i].y - ca2[i].y, dz = ca1[i].z - ca2[i].z;
        toplamKare += dx*dx + dy*dy + dz*dz;
      }
      return { rmsd: Math.sqrt(toplamKare / n), eslesenCA: n };
    }

    document.getElementById("btnRmsd").onclick = function() {
      document.getElementById("pdbDosyaSec").click();
    };

    document.getElementById("pdbDosyaSec").onchange = function(e) {
      let dosya = e.target.files[0];
      if (!dosya) return;
      let okuyucu = new FileReader();
      okuyucu.onload = function(ev) {
        if (ikinciModel) {
          try { viewer.removeModel(ikinciModel); } catch(err) {}
        }
        let uzanti = dosya.name.toLowerCase().endsWith(".cif") ? "cif" : "pdb";
        ikinciModel = viewer.addModel(ev.target.result, uzanti);
        let sonuc = kabschHizalaVeRmsd(model, ikinciModel);
        viewer.setStyle({ model: 0 }, { cartoon: { color: "#38bdf8", opacity: 0.85 } });
        viewer.setStyle({ model: 1 }, { cartoon: { color: "#fb923c", opacity: 0.85 } });
        viewer.zoomTo();
        viewer.render();
        if (sonuc) {
          gosterAnalizBilgi( `<strong style="color:#fb923c;">Yapı Hizalama Tamamlandı</strong> • Karşılaştırılan: <strong>${dosya.name}</strong> (${sonuc.eslesenCA} Cα) • <strong style="color:#fbbf24; font-size:13px;">RMSD = ${sonuc.rmsd.toFixed(3)} Å</strong>`);
        } else {
          gosterAnalizBilgi( "Hizalama için yeterli Cα atomu bulunamadı.");
        }
      };
      okuyucu.readAsText(dosya);
    };

    // MODUL 3: Primer Tasarimi & In-Silico PCR
    function tersTamamlayici(dna) {
      const es = { A: "T", T: "A", G: "C", C: "G" };
      return dna.split("").reverse().map(b => es[b] || "N").join("");
    }
    function primerAnaliz(seq) {
      let gc = (seq.match(/[GC]/g) || []).length;
      let gcYuzde = (gc / seq.length) * 100;
      let at = seq.length - gc;
      let tm = seq.length < 14 ? (2 * at + 4 * gc) : (64.9 + 41 * (gc - 16.4) / seq.length);
      return { gcYuzde: gcYuzde, tm: tm };
    }

    document.getElementById("btnPrimerHesapla").onclick = function() {
      let ham = document.getElementById("dnaGirdi").value.toUpperCase().replace(/[^ATGC]/g, "");
      let pLen = parseInt(document.getElementById("primerUzunluk").value) || 20;
      let ampHedef = parseInt(document.getElementById("hedefAmplikon").value) || 250;
      let sonucDiv = document.getElementById("pcrSonucAlani");

      if (ham.length < pLen * 2 + 10) {
        sonucDiv.innerHTML = `<span style="color:#f87171;">En az ${pLen * 2 + 10} bç uzunluğunda geçerli DNA (A, T, G, C) dizisi girin. (Şu an: ${ham.length} bç)</span>`;
        return;
      }

      let baslangic = 0;
      let bitis = Math.min(ham.length, ampHedef);
      let fwd = ham.slice(baslangic, baslangic + pLen);
      let revKalip = ham.slice(bitis - pLen, bitis);
      let rev = tersTamamlayici(revKalip);

      let fInfo = primerAnaliz(fwd);
      let rInfo = primerAnaliz(rev);
      let ta = Math.min(fInfo.tm, rInfo.tm) - 3.0;

      sonucDiv.innerHTML = `
        <div><strong>İleri Primer (Forward 5'→3'):</strong> (${pLen} bç)</div>
        <code>${fwd}</code>
        <div>GC: <strong>%${fInfo.gcYuzde.toFixed(1)}</strong> • Tm: <strong>${fInfo.tm.toFixed(1)} °C</strong></div>
        <hr style="border-color:#334155; margin:6px 0;">
        <div><strong>Geri Primer (Reverse 5'→3'):</strong> (${pLen} bç)</div>
        <code>${rev}</code>
        <div>GC: <strong>%${rInfo.gcYuzde.toFixed(1)}</strong> • Tm: <strong>${rInfo.tm.toFixed(1)} °C</strong></div>
        <hr style="border-color:#334155; margin:6px 0;">
        <div style="color:#34d399;"><strong>Önerilen Annealing (Ta): ${ta.toFixed(1)} °C</strong> • Amplikon: <strong>${bitis - baslangic} bç</strong></div>
      `;
    };

    function reziduOdakla(chain, resi, tiklananAtom) {
      sonSecim = { chain: chain, resi: resi, atom: tiklananAtom };
      donuyor = false;
      document.getElementById("btnSpin").textContent = "Döndür";
      viewer.spin(false);
      temizleHover();
      temizleEtiketler();
      document.querySelectorAll(".aa-harf").forEach(el => el.classList.remove("aktif", "komsu", "hbag-partner", "cep-rezidu"));

      let hBaglar = analizEtHBaglari(chain, resi);
      cizUcluAtomlar(chain, resi);

      let solAtom = model.selectedAtoms({ chain: chain, resi: resi - 1, atom: "CA" })[0];
      let merkezAtom = tiklananAtom || model.selectedAtoms({ chain: chain, resi: resi, atom: "CA" })[0];
      let sagAtom = model.selectedAtoms({ chain: chain, resi: resi + 1, atom: "CA" })[0];

      if (solAtom) {
        aktifEtiketler.push(viewer.addLabel(`◀ ${solAtom.resn} ${resi - 1}`, {
          position: { x: solAtom.x, y: solAtom.y + 1.4, z: solAtom.z },
          backgroundColor: "rgba(14, 116, 144, 0.90)", borderColor: "#38bdf8", borderThickness: 1,
          fontColor: "#e0f2fe", fontSize: 10.5, inFront: true
        }));
      }
      if (merkezAtom) {
        aktifEtiketler.push(viewer.addLabel(`★ ${merkezAtom.resn} ${resi}`, {
          position: { x: merkezAtom.x, y: merkezAtom.y + 1.6, z: merkezAtom.z },
          backgroundColor: "rgba(180, 83, 9, 0.94)", borderColor: "#fbbf24", borderThickness: 1.5,
          fontColor: "#fef3c7", fontSize: 11.5, inFront: true
        }));
      }
      if (sagAtom) {
        aktifEtiketler.push(viewer.addLabel(`${sagAtom.resn} ${resi + 1} ▶`, {
          position: { x: sagAtom.x, y: sagAtom.y + 1.4, z: sagAtom.z },
          backgroundColor: "rgba(4, 120, 87, 0.90)", borderColor: "#34d399", borderThickness: 1,
          fontColor: "#d1fae5", fontSize: 10.5, inFront: true
        }));
      }

      if (atomEtiketleriAcik) {
        let ucluAtomlar = model.selectedAtoms({ chain: chain, resi: [resi - 1, resi, resi + 1] });
        for (let a of ucluAtomlar) {
          let merkezMi = (a.resi === resi);
          let kenarRenk = a.resi < resi ? "#38bdf8" : (a.resi > resi ? "#34d399" : "#fbbf24");
          let lbl = viewer.addLabel(`${a.atom}`, {
            position: { x: a.x, y: a.y, z: a.z },
            backgroundColor: merkezMi ? "rgba(30, 27, 18, 0.85)" : "rgba(15, 23, 42, 0.75)",
            borderColor: kenarRenk,
            borderThickness: merkezMi ? 1 : 0.7,
            fontColor: merkezMi ? "#fde68a" : "#e2e8f0",
            fontSize: merkezMi ? 10 : 9,
            inFront: true
          });
          aktifEtiketler.push(lbl);
        }
      }

      let merkezEl = document.getElementById(`seq_${chain}_${resi}`);
      let solEl = document.getElementById(`seq_${chain}_${resi - 1}`);
      let sagEl = document.getElementById(`seq_${chain}_${resi + 1}`);
      if (solEl) solEl.classList.add("komsu");
      if (sagEl) sagEl.classList.add("komsu");
      if (merkezEl) {
        merkezEl.classList.add("aktif");
        merkezEl.scrollIntoView({ behavior: "smooth", inline: "center", block: "nearest" });
      }

      if (merkezAtom) {
        let solIsim = solAtom ? `${solAtom.resn} ${resi - 1}` : "Yok";
        let sagIsim = sagAtom ? `${sagAtom.resn} ${resi + 1}` : "Yok";
        let tamAd = (AA_ADLARI[merkezAtom.resn] && AA_ADLARI[merkezAtom.resn][1]) || merkezAtom.resn;
        let hBagNotu = hBaglar.length > 0
          ? ` • <span style="color:#f0abfc;">H-Bağı (${hBaglar.length}): ${hBaglar.map(x => `${x.hedef.resn}${x.hedef.resi} (${x.mesafe.toFixed(2)}Å)`).join(", ")}</span>`
          : ` • <span style="color:#64748b;">Uzak H-bağı yok</span>`;
        gosterAnalizBilgi( `<span style="color:#38bdf8;">◀ ${solIsim}</span> | <strong style="color:#fbbf24;">${merkezAtom.resn} ${resi}</strong> (${tamAd}) | <span style="color:#34d399;">${sagIsim} ▶</span>${hBagNotu}`);
      }

      let odakResiler = [resi - 1, resi, resi + 1];
      for (let prt of aktifPartnerler) {
        if (prt.chain === chain) odakResiler.push(prt.resi);
      }
      viewer.zoomTo({ model: 0, chain: chain, resi: odakResiler }, 450);
      viewer.zoom(0.62);
      viewer.render();
    }

    let sonHoverAnahtar = null;
    viewer.setHoverable({}, true,
      function(atom) {
      if (typeof atom !== "undefined" && atom && atom.resi !== undefined) {
        window._aktifHoverAtom = atom;
        window._aktifHoverZaman = Date.now();
      }
        if (!atom || atom.resi === undefined || atom.model !== 0) return;
        let hKey = String(atom.chain) + "_" + String(atom.resi) + "_" + String(atom.atom);
        if (hKey === sonHoverAnahtar) return;
        sonHoverAnahtar = hKey;
        temizleHover();
        hoverEtiket = viewer.addLabel(
          atom.resn + " " + atom.resi + " (" + atom.chain + ") • " + atom.atom,
          {
            position: { x: atom.x, y: atom.y, z: atom.z },
            backgroundColor: "rgba(15, 23, 42, 0.92)",
            borderColor: "#38bdf8",
            borderThickness: 1,
            fontColor: "#f8fafc",
            fontSize: 12,
            inFront: true
          }
        );
        viewer.render();
      },
      function() {
        if (!sonHoverAnahtar) return;
        sonHoverAnahtar = null;
        temizleHover();
        viewer.render();
      }
    );

    diziSeridi.addEventListener("click", function(e) {
      let hedef = e.target.closest(".aa-harf");
      if (!hedef) return;
      reziduOdakla(hedef.dataset.chain, parseInt(hedef.dataset.resi), null);
    });

    let tumAtomlarAcik = false;
    function tumAtomikGorunumUygula(aktifMi) {
      tumAtomlarAcik = aktifMi;
      let btn = document.getElementById("btnTumAtomlar");
      if (tumAtomlarAcik) {
        temizleHover();
        temizleEtiketler();
        // 1. Sarmal ve tabaka yapisini koruyan yari saydam cartoon omurga
        viewer.setStyle({ model: 0, hetflag: false }, {
          cartoon: { color: "spectrum", opacity: 0.52 }
        });
        // 2. Hidrojenler haric tum agir atomlari (C, N, O, S) ince, temiz stick olarak ekle
        viewer.addStyle({ model: 0, hetflag: false, not: { elem: "H" } }, {
          stick: {
            radius: 0.095,
            colorscheme: "greyCarbon"
          }
        });
        // 3. Suyu gizle, ligandlari parlak zumrut yesili top-cubuk olarak vurgula
        viewer.setStyle({ model: 0, hetflag: true, resn: ["HOH", "WAT"] }, {});
        viewer.setStyle({ model: 0, hetflag: true, not: { resn: ["HOH", "WAT"] } }, {
          stick: { radius: 0.25, colorscheme: "greenCarbon" },
          sphere: { scale: 0.30, colorscheme: "greenCarbon" }
        });
        if (btn) {
          btn.style.backgroundColor = "#b45309";
          btn.style.color = "#ffffff";
        }
        gosterAnalizBilgi("<strong>Tüm Atomlar (Temiz Mod):</strong> Belirgin şerit omurga + ağır atomlar (H hariç, ince stick) ve yeşil ligand vurgusu aktif.");
      } else {
        if (btn) {
          btn.style.backgroundColor = "";
          btn.style.color = "#fef3c7";
        }
        let resetBtn = document.getElementById("btnReset");
        if (resetBtn) resetBtn.click();
        return;
      }
      if (typeof tiklamaBagla === "function") tiklamaBagla();
      viewer.render();
    }

    let _btnTumAtom = document.getElementById("btnTumAtomlar");
    if (_btnTumAtom) {
      _btnTumAtom.addEventListener("click", function() {
        tumAtomikGorunumUygula(!tumAtomlarAcik);
      });
    }

    function tiklamaBagla() {
      viewer.setClickable({}, true, function(atom) {
        if (!atom) return;
        console.log("ATOM_TIKLANDI:", atom.chain, atom.resn, atom.resi, atom.atom);
        if (atom.hetflag && atom.resn !== "HOH" && atom.resn !== "WAT") {
          let idx = ligandListesi.findIndex(l => l.resn === atom.resn && l.chain === atom.chain && l.resi === atom.resi);
          if (idx !== -1) {
            document.getElementById("panelLigand").style.display = "flex";
            ligandSecici.value = String(idx);
            window._sonAtomTiklamaZamani = Date.now();
            odaklaLigandCebi(idx);
            return;
          }
        }
        if (atom.resi !== undefined) {
          window._sonAtomTiklamaZamani = Date.now();
          reziduOdakla(atom.chain, atom.resi, atom);
        }
      });
    }
    tiklamaBagla();

    (function() {
      let tuvalEl = document.getElementById("tuval");
      let basX = 0, basY = 0, basZaman = 0;
      tuvalEl.addEventListener("pointerdown", function(e) {
        if (e.button !== 0) return;
        basX = e.clientX;
        basY = e.clientY;
        basZaman = Date.now();
      }, true);
      tuvalEl.addEventListener("pointerup", function(e) {
        if (e.button !== 0) return;
        let mesafe = Math.hypot(e.clientX - basX, e.clientY - basY);
        let sure = Date.now() - basZaman;
        if (mesafe < 8 && sure < 500) {
          let hAtom = window._aktifHoverAtom;
          let gecerli = hAtom && (Date.now() - (window._aktifHoverZaman || 0) < 1200);
          if (gecerli && hAtom.resi !== undefined) {
            window._sonAtomTiklamaZamani = Date.now();
            if (hAtom.hetflag && hAtom.resn !== "HOH" && hAtom.resn !== "WAT") {
              let idx = ligandListesi.findIndex(l => l.resn === hAtom.resn && l.chain === hAtom.chain && l.resi === hAtom.resi);
              if (idx !== -1) {
                document.getElementById("panelLigand").style.display = "flex";
                ligandSecici.value = String(idx);
                odaklaLigandCebi(idx);
                return;
              }
            }
            reziduOdakla(hAtom.chain, hAtom.resi, hAtom);
          }
        }
      }, true);
    })();

    document.getElementById("btnMenuAcKapa").onclick = function() {
      let kutu = document.getElementById("hudButonlarKutu");
      let acikMi = kutu.classList.toggle("acik");
      this.textContent = acikMi ? "✕ Araçlar ▴" : "⚙ Araçlar ▾";
    };

    document.getElementById("btnLigand").onclick = function() {
      let p = document.getElementById("panelLigand");
      document.getElementById("panelPcr").style.display = "none";
      p.style.display = (p.style.display === "flex") ? "none" : "flex";
      if (p.style.display === "flex" && ligandListesi.length > 0) {
        odaklaLigandCebi(parseInt(ligandSecici.value) || 0);
      }
    };
    ligandSecici.onchange = function() {
      odaklaLigandCebi(parseInt(this.value) || 0);
    };
    document.getElementById("kapatLigand").onclick = () => document.getElementById("panelLigand").style.display = "none";

    document.getElementById("btnPcr").onclick = function() {
      let p = document.getElementById("panelPcr");
      document.getElementById("panelLigand").style.display = "none";
      p.style.display = (p.style.display === "flex") ? "none" : "flex";
    };
    document.getElementById("kapatPcr").onclick = () => document.getElementById("panelPcr").style.display = "none";

    document.getElementById("btnHBag").onclick = function() {
      hBaglariAcik = !hBaglariAcik;
      this.style.borderColor = hBaglariAcik ? "#e879f9" : "rgba(148, 163, 184, 0.24)";
      this.style.color = hBaglariAcik ? "#f5d0fe" : "#e2e8f0";
      if (sonSecim) reziduOdakla(sonSecim.chain, sonSecim.resi, sonSecim.atom);
    };

    document.getElementById("btnAtomEtiket").onclick = function() {
      atomEtiketleriAcik = !atomEtiketleriAcik;
      this.style.borderColor = atomEtiketleriAcik ? "#60a5fa" : "rgba(148, 163, 184, 0.24)";
      if (sonSecim) reziduOdakla(sonSecim.chain, sonSecim.resi, sonSecim.atom);
    };

    document.getElementById("btnOk").onclick = function() {
      okGorunur = !okGorunur;
      if (okGorunur) {
        ncOkCiz();
        this.style.borderColor = "#60a5fa";
      } else {
        if (okSekli) viewer.removeShape(okSekli);
        if (nEtiket) viewer.removeLabel(nEtiket);
        if (cEtiket) viewer.removeLabel(cEtiket);
        this.style.borderColor = "rgba(148, 163, 184, 0.24)";
      }
      viewer.render();
    };

    document.getElementById("btnSpin").onclick = function() {
      donuyor = !donuyor;
      viewer.spin(donuyor ? "y" : false, 0.35);
      this.textContent = donuyor ? "Durdur" : "Döndür";
    };

    document.getElementById("btnSurf").onclick = function() {
      yuzeyAcik = !yuzeyAcik;
      if (yuzeyAcik) {
        viewer.addSurface($3Dmol.SurfaceType.VDW, { opacity: 0.30, color: "#cbd5e1" });
        this.style.borderColor = "#60a5fa";
      } else {
        viewer.removeAllSurfaces();
        this.style.borderColor = "rgba(148, 163, 184, 0.24)";
      }
      viewer.render();
    };

    document.getElementById("btnReset").onclick = function() {
      sonSecim = null;
      aktifPartnerler = [];
      temizleHover();
      temizleHBaglari();
      if (ikinciModel) {
        try { viewer.removeModel(ikinciModel); } catch(err) {}
        ikinciModel = null;
      }
      aktifZincir = "ALL";
      suGizli = false;
      if (zincirSeciciEl) zincirSeciciEl.value = "ALL";
      if (btnSuGizle) { btnSuGizle.textContent = "Su: Açık"; btnSuGizle.style.borderColor = "#38bdf8"; }
      diziSeridiGuncelle("ALL");
      viewer.setStyle({ model: 0 }, TEMEL_STIL);
      temizleEtiketler();
      document.querySelectorAll(".aa-harf").forEach(el => el.classList.remove("aktif", "komsu", "hbag-partner", "cep-rezidu"));
      viewer.zoomTo();
      viewer.zoom(1.45);
      viewer.render();
      bilgiSol.innerHTML = "";
      bilgiKutusu.style.display = "none";
      sonRaporVerisi = null;
    };

    viewer.zoomTo();
    viewer.zoom(1.45);
    viewer.render();
    if (typeof viewer.isDragging !== "undefined") viewer.isDragging = false;
    document.addEventListener("pointerup", function() {
      if (viewer && typeof viewer.isDragging !== "undefined") viewer.isDragging = false;
    }, true);
    el.addEventListener("mousedown", () => {
      if (donuyor) {
        donuyor = false;
        document.getElementById("btnSpin").textContent = "Döndür";
        viewer.spin(false);
      }
    });

    let sonRaporVerisi = null;

    function anlikAnalizMetniUret() {
      let satirlar = [
        "====================================================================",
        "BİYOİNFORMATİK 3D YAPI VE MOLEKÜLER ETKİLEŞİM RAPORU",
        "====================================================================",
        `Yapı Başlığı   : ${SAYFA_BASLIK}`,
        `Açıklama       : ${SAYFA_ALT_BASLIK}`,
        `Format         : ${FORMAT_TIPI.toUpperCase()}`,
        `Toplam Atom    : ${tumAtomlar.length}`,
        `Toplam Rezidü  : ${reziduler.length}`,
        `Ligand Sayısı  : ${ligandListesi.length}`,
        `Tarih / Saat   : ${new Date().toLocaleString("tr-TR")}`,
        "--------------------------------------------------------------------"
      ];

      if (ligandListesi.length > 0) {
        satirlar.push("TESPİT EDİLEN LİGAND / KOFAKTÖRLER (HETATM):");
        for (let l of ligandListesi) {
          satirlar.push(`  • ${l.resn} (Zincir ${l.chain}, Pozisyon ${l.resi}, ${l.atomlar.length} atom)`);
        }
        satirlar.push("--------------------------------------------------------------------");
      }

      let aktifAnaliz = (bilgiSol && bilgiSol.innerText) ? bilgiSol.innerText.trim() : "";
      if (aktifAnaliz) {
        satirlar.push("SON SEÇİLİ REZİDÜ / AKTİF CEP / H-BAĞI ÖZETİ:");
        satirlar.push(`  ${aktifAnaliz}`);
        satirlar.push("--------------------------------------------------------------------");
      }

      let ligDetay = document.getElementById("ligandBilgiKutu");
      if (ligDetay && ligDetay.innerText && !ligDetay.innerText.includes("Ligand seçildiğinde")) {
        satirlar.push("LİGAND BAĞLANMA CEBİ DETAYI (4.5 Å):");
        satirlar.push(`  ${ligDetay.innerText.trim()}`);
        satirlar.push("--------------------------------------------------------------------");
      }

      if (sonSecim) {
        let seciliAtomlar = model.selectedAtoms({ model: 0, chain: sonSecim.chain, resi: sonSecim.resi });
        if (seciliAtomlar.length > 0) {
          let mAtom = seciliAtomlar[0];
          let baglar = hesaplaHBaglari(sonSecim.chain, sonSecim.resi);
          satirlar.push(`SEÇİLİ REZİDÜ H-BAĞI ANALİZİ (${mAtom.resn} ${sonSecim.resi}, Zincir ${sonSecim.chain}, Eşik: 2.2 - 3.2 Å):`);
          if (baglar.length === 0) {
            satirlar.push("  • Uzak (|i-j| > 2) hidrojen bağı tespit edilmedi.");
          } else {
            for (let b of baglar) {
              satirlar.push(`  • ${b.kaynak.resn}${b.kaynak.resi}:${b.kaynak.atom} <---> ${b.hedef.resn}${b.hedef.resi}:${b.hedef.atom} (Zincir ${b.hedef.chain}) | Mesafe: ${b.mesafe.toFixed(2)} Å`);
            }
          }
          satirlar.push("--------------------------------------------------------------------");
        }
      }

      satirlar.push("NOT: Bu rapor BioLab Docking Studio 3D Analiz Motoru tarafından üretilmiştir.");
      return satirlar.join("\n");
    }

    let btnPngKaydet = document.getElementById("btnPngKaydet");
    if (btnPngKaydet) {
      btnPngKaydet.onclick = function() {
        let seffaf = confirm("Makale/sunum için arka plan ŞEFFAF olsun mu?\n\nTamam = Şeffaf Arka Plan (Transparent PNG)\nİptal = Mevcut Koyu Sahne Rengi");
        let temizAd = SAYFA_BASLIK.replace(/[^A-Za-z0-9_-]/g, "_").slice(0, 32) || "molekul_3d";
        if (seffaf) {
          viewer.setBackgroundColor(0x000000, 0);
          viewer.render();
        }
        setTimeout(() => {
          try {
            let veriUrl = viewer.pngURI();
            localStorage.setItem("__3D_EXPORT_PAYLOAD__", JSON.stringify({
              tip: "png",
              dosyaAdi: `${temizAd}_3D.png`,
              veri: veriUrl
            }));
            document.title = "__3D_EXPORT_READY__";
          } catch (err) {
            alert("PNG oluşturulurken hata oluştu: " + err);
          } finally {
            if (seffaf) {
              viewer.setBackgroundColor("#101522", 1);
              viewer.render();
            }
          }
        }, 80);
      };
    }

    let btnRaporIndir = document.getElementById("btnRaporIndir");
    if (btnRaporIndir) {
      btnRaporIndir.onclick = function() {
        let temizAd = SAYFA_BASLIK.replace(/[^A-Za-z0-9_-]/g, "_").slice(0, 32) || "molekul_analiz";
        let raporMetni = anlikAnalizMetniUret();
        localStorage.setItem("__3D_EXPORT_PAYLOAD__", JSON.stringify({
          tip: "txt",
          dosyaAdi: `${temizAd}_Analiz_Raporu.txt`,
          veri: raporMetni
        }));
        document.title = "__3D_EXPORT_READY__";
      };
    }

    let btnTamEkran = document.getElementById("btnTamEkran");
    let tuvalGenis = false;
    if (btnTamEkran) {
      btnTamEkran.onclick = function() {
        tuvalGenis = !tuvalGenis;
        btnTamEkran.textContent = tuvalGenis ? "✕" : "⛶";
        btnTamEkran.title = tuvalGenis ? "Normal Görünüme Dön" : "3D Alanı Genişlet";
        document.title = "__TOGGLE_3D_EXPAND__";
        setTimeout(() => { viewer.resize(); viewer.render(); }, 100);
      };
      document.addEventListener("keydown", (e) => {
        if (e.key === "Escape" && tuvalGenis) {
          btnTamEkran.click();
        }
      });
    }
  });
</script>
</body>
</html>"""
        return html_govde.replace("__JS_BLOK__", js_blok).replace("__AYAR_SCRIPTI__", ayar_scripti)

    def _ucboyut_sonuc_goster(self, rapor, html_yolu, hata):
        self.ucboyut_btn.setEnabled(True)
        if hata:
            self.ucboyut_durum.setStyleSheet("color: #f87171;")
            self.ucboyut_durum.setText(f"Hata: {hata}")
            QMessageBox.critical(self, "3D Yapı Hatası", hata)
            return
        self.ucboyut_durum.setStyleSheet("color: #34d399;")
        self.ucboyut_durum.setText("3D yapı başarıyla indirildi ve etkileşimli pencerede açıldı.")
        self.ucboyut_rapor.setPlainText(rapor)
        self.son_3d_html_yolu = html_yolu
        self._son_3d_html_ac()

    def _son_3d_html_ac(self):
        if not self.son_3d_html_yolu or not os.path.exists(self.son_3d_html_yolu):
            return
        if WEBENGINE_VAR:
            self.ucboyut_tuval.setUrl(QUrl.fromLocalFile(os.path.abspath(self.son_3d_html_yolu)))
        else:
            # WebEngine yoksa dogrudan Matplotlib 3D ile uygulama icinde ciz
            klasor = os.path.dirname(self.son_3d_html_yolu)
            kok_ad = os.path.basename(self.son_3d_html_yolu).replace("_3D.html", "")
            pdb_yol = os.path.join(klasor, kok_ad + ".pdb")
            sdf_yol = os.path.join(klasor, kok_ad + ".sdf")
            self.ucboyut_ax.clear()
            self.ucboyut_ax.set_facecolor("#0b1120")
            self.ucboyut_ax.axis("off")

            xs, ys, zs, renkler = [], [], [], []
            if os.path.exists(pdb_yol):
                for s in open(pdb_yol, "r", encoding="utf-8", errors="replace"):
                    if s.startswith("ATOM") and s[12:16].strip() == "CA":
                        xs.append(float(s[30:38]))
                        ys.append(float(s[38:46]))
                        zs.append(float(s[46:54]))
                if xs:
                    self.ucboyut_ax.plot(xs, ys, zs, color="#38bdf8", linewidth=1.8, alpha=0.9)
                    self.ucboyut_ax.scatter(xs, ys, zs, c=range(len(xs)), cmap="plasma", s=16)
                    self.ucboyut_ax.set_title(f"{kok_ad} — 3D Cα Protein Omurgası (Fareyle Döndürün)", color="#f8fafc", fontsize=10)
            elif os.path.exists(sdf_yol):
                renk_harita = {"C": "#94a3b8", "O": "#ef4444", "N": "#3b82f6", "S": "#eab308", "F": "#22c55e", "Cl": "#16a34a", "H": "#f8fafc"}
                satirlar = open(sdf_yol, "r", encoding="utf-8", errors="replace").read().splitlines()
                if len(satirlar) > 4:
                    try:
                        atom_say = int(satirlar[3][:3].strip())
                        bag_say = int(satirlar[3][3:6].strip())
                        for i in range(4, 4 + atom_say):
                            parca = satirlar[i].split()
                            xs.append(float(parca[0]))
                            ys.append(float(parca[1]))
                            zs.append(float(parca[2]))
                            renkler.append(renk_harita.get(parca[3], "#a855f7"))
                        for j in range(4 + atom_say, 4 + atom_say + bag_say):
                            a1 = int(satirlar[j][:3].strip()) - 1
                            a2 = int(satirlar[j][3:6].strip()) - 1
                            self.ucboyut_ax.plot([xs[a1], xs[a2]], [ys[a1], ys[a2]], [zs[a1], zs[a2]], color="#64748b", linewidth=2.0)
                        self.ucboyut_ax.scatter(xs, ys, zs, c=renkler, s=95, edgecolors="#0f172a", depthshade=True)
                        self.ucboyut_ax.set_title(f"{kok_ad} — 3D Molekül Yapısı (Fareyle Döndürün)", color="#f8fafc", fontsize=10)
                    except Exception:
                        pass
            self.ucboyut_tuval.draw()


    def _tab2_dosya_yukle(self):
        dosyalar, _ = QFileDialog.getOpenFileNames(
            self,
            "Deney Klasörüne Dosya Yükle",
            os.path.expanduser("~"),
            "Biyoinformatik Dosyaları (*.pdb *.cif *.sdf *.mol2 *.fasta *.fa *.fna *.faa *.csv *.tsv *.txt);;Tüm Dosyalar (*)"
        )
        if not dosyalar:
            return
        ana_klasor = self._aktif_deney_klasoru()
        for src in dosyalar:
            ext = os.path.splitext(src)[1].lower()
            alt = "3D_Yapilar" if ext in (".pdb", ".cif", ".sdf", ".mol2") else ("Diziler_FASTA" if ext in (".fasta", ".fa", ".fna", ".faa") else "Diger_Veriler")
            hedef_dir = os.path.join(ana_klasor, alt)
            os.makedirs(hedef_dir, exist_ok=True)
            shutil.copy2(src, os.path.join(hedef_dir, os.path.basename(src)))
        self.deney_dosyalarini_yenile()
        self._dock_deney_dosyalarini_tara()

    def _tab2_secili_3d_ac(self):
        from PySide6.QtWidgets import QListWidget, QTreeWidget, QMessageBox
        from PySide6.QtWebEngineWidgets import QWebEngineView

        secili_yol = None
        aranan_metin = ""

        tab2_w = self.sekmeler.widget(1)
        if tab2_w:
            for lw in tab2_w.findChildren(QListWidget):
                it = lw.currentItem()
                if it:
                    val = it.data(256) or it.data(32)
                    if val and os.path.exists(str(val)):
                        secili_yol = str(val)
                    else:
                        aranan_metin = it.text().strip()
                    break

            if not secili_yol and not aranan_metin:
                for tw in tab2_w.findChildren(QTreeWidget):
                    it = tw.currentItem()
                    if it:
                        val = it.data(0, 256) or it.data(0, 32)
                        if val and os.path.exists(str(val)):
                            secili_yol = str(val)
                        else:
                            aranan_metin = it.text(0).strip()
                        break

        if not secili_yol and aranan_metin:
            temiz_ad = aranan_metin.split("  (")[0].split(" [")[0].strip()
            for kok_dir in [self._aktif_deney_klasoru(), os.path.expanduser(self.ayarlar["ana_yol"])]:
                for kok, _, dosyalar in os.walk(kok_dir):
                    for d in dosyalar:
                        if d == temiz_ad or temiz_ad in d:
                            secili_yol = os.path.join(kok, d)
                            break
                    if secili_yol:
                        break
                if secili_yol:
                    break

        if not secili_yol or not os.path.exists(secili_yol):
            QMessageBox.information(self, "Yapı Seçilmedi", "Lütfen listeden önce bir 3D yapı dosyası (.pdb, .cif, .sdf veya .mol2) seçin.")
            return

        uzanti = os.path.splitext(secili_yol)[1].lower().lstrip(".")
        if uzanti not in ("pdb", "cif", "sdf", "mol2"):
            QMessageBox.warning(self, "Desteklenmeyen Format", f"Seçilen dosya ({os.path.basename(secili_yol)}) 3D yapı formatında değil.\nLütfen .pdb, .cif, .sdf veya .mol2 uzantılı bir dosya seçin.")
            return

        veri = open(secili_yol, "r", encoding="utf-8", errors="replace").read()
        stil = '{ cartoon: { color: "spectrum" } }' if uzanti in ("pdb", "cif") else '{ stick: { radius: 0.22 }, sphere: { scale: 0.3 } }'
        html = self._3dmol_html_uret(f"Deney Yapısı: {os.path.basename(secili_yol)}", secili_yol, veri, uzanti, stil)

        if WEBENGINE_VAR:
            self._3d_html_yukle(html)
        else:
            hedef_html = os.path.splitext(secili_yol)[0] + "_3D.html"
            with open(hedef_html, "w", encoding="utf-8") as hf:
                hf.write(html)
            self.son_3d_html_yolu = hedef_html
            self._son_3d_html_ac()
        self.sekmeler.setCurrentIndex(3)

    def _dock_deney_dosyalarini_tara(self):
        if not hasattr(self, "cmb_dock_reseptor"):
            return
        onceki_rec = self.cmb_dock_reseptor.currentData()
        onceki_lig = self.cmb_dock_ligand.currentData()

        self.cmb_dock_reseptor.blockSignals(True)
        self.cmb_dock_ligand.blockSignals(True)
        self.cmb_dock_reseptor.clear()
        self.cmb_dock_ligand.clear()

        ana_klasor = self._aktif_deney_klasoru()
        proteinler = []
        ligandlar = []

        for kok, _, dosyalar in os.walk(ana_klasor):
            if "Docking_Sonuclari" in kok:
                continue
            for d in sorted(dosyalar):
                tam = os.path.join(kok, d)
                alt = d.lower()
                if alt.endswith((".pdb", ".cif")):
                    atom_say = 0
                    try:
                        with open(tam, "r", encoding="utf-8", errors="replace") as f:
                            for s in f:
                                if s.startswith("ATOM") or "_atom_site.group_PDB" in s:
                                    atom_say += 1
                                    if atom_say >= 10:
                                        break
                    except Exception:
                        pass
                    if atom_say >= 10:
                        proteinler.append((f"{d}  [Protein • {os.path.basename(kok)}]", tam))
                    else:
                        ligandlar.append((f"{d}  [Molekül • {os.path.basename(kok)}]", tam))
                elif alt.endswith((".sdf", ".mol2")):
                    ligandlar.append((f"{d}  [Ligand • {os.path.basename(kok)}]", tam))

        if not proteinler:
            self.cmb_dock_reseptor.addItem("(Bu deneyde henüz protein yok)", None)
        else:
            for et, yol in proteinler:
                self.cmb_dock_reseptor.addItem(et, yol)

        if not ligandlar:
            self.cmb_dock_ligand.addItem("(Bu deneyde henüz ligand yok)", None)
        else:
            for et, yol in ligandlar:
                self.cmb_dock_ligand.addItem(et, yol)

        if onceki_rec:
            idx_r = self.cmb_dock_reseptor.findData(onceki_rec)
            if idx_r >= 0:
                self.cmb_dock_reseptor.setCurrentIndex(idx_r)
        if onceki_lig:
            idx_l = self.cmb_dock_ligand.findData(onceki_lig)
            if idx_l >= 0:
                self.cmb_dock_ligand.setCurrentIndex(idx_l)

        self.cmb_dock_reseptor.blockSignals(False)
        self.cmb_dock_ligand.blockSignals(False)

        self._dock_combo_reseptor_degisti()
        self._dock_combo_ligand_degisti()

    def _dock_combo_reseptor_degisti(self):
        yol = self.cmb_dock_reseptor.currentData()
        self._secili_reseptor = yol
        if yol and os.path.exists(yol):
            self._dock_aktif_cep_bul()

    def _dock_combo_ligand_degisti(self):
        self._secili_ligand = self.cmb_dock_ligand.currentData()

    def _dock_reseptor_sec(self):
        from PySide6.QtWidgets import QFileDialog
        yol, _ = QFileDialog.getOpenFileName(self, "Reseptör Proteini Seç", self._aktif_deney_klasoru(), "PDB Dosyaları (*.pdb *.cif)")
        if yol:
            self.cmb_dock_reseptor.addItem(f"{os.path.basename(yol)}  [Harici]", yol)
            self.cmb_dock_reseptor.setCurrentIndex(self.cmb_dock_reseptor.count() - 1)

    def _dock_ligand_sec(self):
        from PySide6.QtWidgets import QFileDialog
        yol, _ = QFileDialog.getOpenFileName(self, "Ligand Molekülünü Seç", self._aktif_deney_klasoru(), "Molekül Dosyaları (*.sdf *.pdb *.mol2)")
        if yol:
            self.cmb_dock_ligand.addItem(f"{os.path.basename(yol)}  [Harici]", yol)
            self.cmb_dock_ligand.setCurrentIndex(self.cmb_dock_ligand.count() - 1)

    def _dock_aktif_cep_bul(self):
        if not self._secili_reseptor or not os.path.exists(self._secili_reseptor):
            return
        het_koord = []
        ca_koord = []
        for satir in open(self._secili_reseptor, "r", encoding="utf-8", errors="replace"):
            if satir.startswith("HETATM") and satir[17:20].strip() not in ("HOH", "WAT", "SO4", "PO4", "GOL", "EDO", "PEG", "DMS", "ACT", "CL", "NA", "MG", "ZN", "CA", "NAG", "BMA", "MAN", "FUC", "NDG"):
                try:
                    het_koord.append((float(satir[30:38]), float(satir[38:46]), float(satir[46:54])))
                except ValueError:
                    pass
            elif satir.startswith("ATOM") and satir[12:16].strip() == "CA":
                try:
                    ca_koord.append((float(satir[30:38]), float(satir[38:46]), float(satir[46:54])))
                except ValueError:
                    pass
        hedef = het_koord if het_koord else ca_koord
        if hedef:
            cx = sum(p[0] for p in hedef) / len(hedef)
            cy = sum(p[1] for p in hedef) / len(hedef)
            cz = sum(p[2] for p in hedef) / len(hedef)
            self.inp_cx.setText(f"{cx:.2f}")
            self.inp_cy.setText(f"{cy:.2f}")
            self.inp_cz.setText(f"{cz:.2f}")
            kaynak = "Mevcut kristal ligand merkezi" if het_koord else "Protein geometrik merkezi"
            self.dock_cikti.append(f"[BİLGİ] {kaynak} bulundu -> X:{cx:.2f}, Y:{cy:.2f}, Z:{cz:.2f}")

    def _dock_toplu_calistir(self):
        if not self._secili_reseptor or not os.path.exists(self._secili_reseptor):
            self.dock_cikti.setPlainText("Lütfen önce 1. Reseptör (Deney Proteinleri) menüsünden bir hedef protein seçin.")
            return

        ligandlar = []
        gorulen_cid = set()
        for i in range(self.cmb_dock_ligand.count()):
            yol = self.cmb_dock_ligand.itemData(i)
            etiket = self.cmb_dock_ligand.itemText(i)
            if yol and os.path.exists(yol):
                m_cid = re.search(r"_CID(\d+)\.", os.path.basename(yol))
                if m_cid:
                    if m_cid.group(1) in gorulen_cid:
                        continue
                    gorulen_cid.add(m_cid.group(1))
                ligandlar.append((etiket, yol))

        if not ligandlar:
            self.dock_cikti.setPlainText("Aktif deney klasöründe taranacak ligand (.sdf / .mol2 / .pdb) bulunamadı.")
            return

        vina_bin = _arac_yolu_bul("vina")
        obabel_bin = _arac_yolu_bul("obabel")
        if not vina_bin or not obabel_bin:
            self.dock_cikti.setPlainText("HATA: Sistemde 'vina' veya 'obabel' bulunamadı.")
            return

        dock_klasor = os.path.join(self._aktif_deney_klasoru(), "Docking_Sonuclari")
        os.makedirs(dock_klasor, exist_ok=True)

        self.btn_vina_baslat.setEnabled(False)
        self.btn_batch_vina.setEnabled(False)
        baslik_metni = (
            "=== TOPLU SANAL TARAMA (BATCH VIRTUAL SCREENING) BAŞLATILDI ===\n"
            + f"Hedef Reseptör : {os.path.basename(self._secili_reseptor)}\n"
            + f"Taranacak Ligand: {len(ligandlar)} adet\n"
            + f"Grid Merkezi    : X={self.inp_cx.text().strip()}, Y={self.inp_cy.text().strip()}, Z={self.inp_cz.text().strip()} (Kutu: {self.inp_boyut.text().strip()} Å)\n"
            + ("=" * 65) + "\n"
        )
        self.dock_cikti.setPlainText(baslik_metni)

        self.batch_worker = TopluDockingWorker(
            self._secili_reseptor, ligandlar, dock_klasor, vina_bin, obabel_bin,
            self.inp_cx.text().strip(), self.inp_cy.text().strip(), self.inp_cz.text().strip(),
            self.inp_boyut.text().strip(), self.inp_exh.text().strip()
        )
        self.batch_worker.ilerleme.connect(lambda msg: self.dock_cikti.append(msg))
        self.batch_worker.bitti.connect(self._dock_toplu_bitti)
        threading.Thread(target=self.batch_worker.calistir, daemon=True).start()

    def _dock_toplu_bitti(self, sonuclar, hata):
        self.btn_vina_baslat.setEnabled(True)
        self.btn_batch_vina.setEnabled(True)
        if hata:
            self.dock_cikti.append("\n[HATA] Toplu tarama durdu: " + str(hata))
            return
        if not sonuclar:
            self.dock_cikti.append("\n[UYARI] Hiçbir ligand için geçerli bağlanma skoru üretilemedi.")
            return

        self.dock_cikti.append("\n" + ("=" * 65))
        self.dock_cikti.append("SIRALI BAĞLANMA ENERJİSİ TABLOSU (EN GÜÇLÜDEN EN ZAYIFA):")
        self.dock_cikti.append(f"{'Sıra':<5} {'Bileşik Adı':<30} {'Skor (kcal/mol)':<17} {'Lipinski'}")
        self.dock_cikti.append("-" * 65)
        for sira, item in enumerate(sonuclar, 1):
            self.dock_cikti.append(
                f"#{sira:<4} {item['Bilesik'][:29]:<30} {item['En_Iyi_Afinitesi_kcal_mol']:>8.2f} kcal/mol  {item['Lipinski']}"
            )

        self._son_kompleks_pdb = sonuclar[0]["Kompleks_Yolu"]
        self.dock_cikti.append("=" * 65)
        self.dock_cikti.append(f"[EN İYİ ADAY] {sonuclar[0]['Bilesik']} ({sonuclar[0]['En_Iyi_Afinitesi_kcal_mol']:.2f} kcal/mol)")
        self.dock_cikti.append("Sağ üstteki 'En İyi Pozu 3D Sahnede Aç →' butonu en yüksek skorlu bileşiği açar.")

        try:
            import pandas as pd
            excel_yol = os.path.join(self._aktif_deney_klasoru(), "Docking_Sonuclari", "toplu_docking_sonuclari.xlsx")
            df = pd.DataFrame([{k: v for k, v in r.items() if k != "Kompleks_Yolu"} for r in sonuclar])
            _excel_guzel_kaydet(df, excel_yol)
            self.dock_cikti.append(f"[EXCEL KAYDEDİLDİ] {excel_yol}")
            self.deney_dosyalarini_yenile()
        except Exception as e:
            self.dock_cikti.append(f"[NOT] Excel kaydı yapılamadı: {e}")

    def _dock_vina_calistir(self):
        if not self._secili_reseptor or not self._secili_ligand:
            self.dock_cikti.setPlainText("Lütfen önce hem Reseptör (.pdb) hem de Ligand (.sdf/.pdb) dosyasını seçin.")
            return

        vina_bin = _arac_yolu_bul("vina")
        obabel_bin = _arac_yolu_bul("obabel")
        if not vina_bin or not obabel_bin:
            self.dock_cikti.setPlainText("HATA: Sistemde 'vina' veya 'obabel' bulunamadı.\nWindows'ta Kurulum_Baslat.bat ile kurulum yapabilir, Linux'ta conda-forge üzerinden autodock-vina ve openbabel kurabilirsiniz.")
            return

        dock_klasor = os.path.join(self._aktif_deney_klasoru(), "Docking_Sonuclari")
        os.makedirs(dock_klasor, exist_ok=True)

        self.btn_vina_baslat.setEnabled(False)
        self.btn_batch_vina.setEnabled(False)
        self.dock_cikti.clear()

        self.tekli_worker = TekliDockingWorker(
            self._secili_reseptor, self._secili_ligand, dock_klasor, vina_bin, obabel_bin,
            self.inp_cx.text().strip(), self.inp_cy.text().strip(), self.inp_cz.text().strip(),
            self.inp_boyut.text().strip(), self.inp_exh.text().strip()
        )
        self.tekli_worker.ilerleme.connect(lambda msg: self.dock_cikti.append(msg))
        self.tekli_worker.bitti.connect(self._dock_tekli_bitti)
        threading.Thread(target=self.tekli_worker.calistir, daemon=True).start()

    def _dock_tekli_bitti(self, kompleks_pdb, hata):
        self.btn_vina_baslat.setEnabled(True)
        self.btn_batch_vina.setEnabled(True)
        if hata:
            self.dock_cikti.append(f"\n[HATA] {hata}")
            return
        self._son_kompleks_pdb = kompleks_pdb
        self.dock_cikti.append(f"\n[TAMAMLANDI] Kompleks 3D analize hazır: {kompleks_pdb}")
        self.dock_cikti.append("Sağ üstteki 'En İyi Pozu 3D Sahnede Aç →' butonuna basıp ligandı ve H-bağlarını inceleyebilirsiniz.")
        self.deney_dosyalarini_yenile()

    def _dock_sonuc_3d_ac(self):
        from PySide6.QtCore import QTimer
        import json
        if not self._son_kompleks_pdb or not os.path.exists(self._son_kompleks_pdb):
            self.dock_cikti.append("Önce AutoDock Vina simülasyonunu çalıştırın.")
            return
        veri = open(self._son_kompleks_pdb, "r", encoding="utf-8", errors="replace").read()

        skor_satirlari = []
        for s in veri.splitlines():
            if s.startswith("REMARK VINA_POZ "):
                p_list = s.split()
                if len(p_list) >= 5:
                    skor_satirlari.append({
                        "poz": p_list[2],
                        "aff": p_list[3],
                        "rmsd_l": p_list[4],
                        "rmsd_u": p_list[5] if len(p_list) > 5 else "0.000"
                    })

        stil = '{ cartoon: { color: "spectrum", opacity: 0.85 } }'
        html = self._3dmol_html_uret(f"Docking Kompleksi: {os.path.basename(self._son_kompleks_pdb)}", self._son_kompleks_pdb, veri, "pdb", stil)

        skor_json = json.dumps(skor_satirlari, ensure_ascii=False)
        ek_js = f"""
        setTimeout(function() {{
            try {{
                if (typeof viewer !== "undefined" && viewer) {{
                    viewer.addStyle({{ resn: "LIG" }}, {{ stick: {{ radius: 0.24, colorscheme: "greenCarbon" }}, sphere: {{ scale: 0.28, colorscheme: "greenCarbon" }} }});
                    viewer.zoomTo({{ resn: "LIG" }});
                    viewer.zoom(0.85);
                    viewer.render();
                }}
                let p = document.getElementById("panelLigand");
                let sel = document.getElementById("ligandSecici");
                if (p && sel && sel.options.length > 0 && sel.options[0].value !== "") {{
                    p.style.display = "flex";
                    sel.value = "0";
                    sel.dispatchEvent(new Event("change"));
                }}

                let skorlar = {skor_json};
                if (skorlar && skorlar.length > 0 && !document.getElementById("vinaSkorKutu")) {{
                    let enIyi = skorlar[0];
                    let affVal = parseFloat(enIyi.aff);
                    let renk = affVal <= -8.0 ? "#34d399" : (affVal <= -6.0 ? "#fbbf24" : "#f87171");
                    let satirHtml = skorlar.map(r =>
                        `<tr style="border-bottom:1px solid rgba(148,163,184,0.12);${{r.poz === '1' ? 'background:rgba(52,211,153,0.12);font-weight:600;' : ''}}">
                            <td style="padding:3px 6px;">#${{r.poz}}</td>
                            <td style="padding:3px 6px;color:${{parseFloat(r.aff) <= -8.0 ? '#34d399' : '#e2e8f0'}};">${{r.aff}}</td>
                            <td style="padding:3px 6px;color:#94a3b8;">${{r.rmsd_l}}</td>
                        </tr>`
                    ).join("");

                    let kutu = document.createElement("div");
                    kutu.id = "vinaSkorKutu";
                    kutu.style.cssText = "position:fixed;bottom:42px;left:14px;z-index:9999;background:rgba(15,23,42,0.92);border:1px solid rgba(148,163,184,0.28);border-radius:10px;padding:8px 10px;color:#f8fafc;font-family:sans-serif;font-size:11px;backdrop-filter:blur(6px);max-width:240px;box-shadow:0 8px 24px rgba(0,0,0,0.45);";
                    kutu.innerHTML = `
                        <div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:6px;gap:10px;">
                            <span style="font-weight:700;color:#38bdf8;">Vina Bağlanma Skoru</span>
                            <span style="background:rgba(15,23,42,0.9);border:1px solid ${{renk}};color:${{renk}};padding:2px 6px;border-radius:6px;font-weight:700;">${{enIyi.aff}} kcal/mol</span>
                        </div>
                        <div style="max-height:135px;overflow-y:auto;">
                            <table style="width:100%;border-collapse:collapse;text-align:left;font-size:10.5px;">
                                <thead>
                                    <tr style="color:#94a3b8;border-bottom:1px solid rgba(148,163,184,0.25);">
                                        <th style="padding:2px 6px;">Poz</th>
                                        <th style="padding:2px 6px;">kcal/mol</th>
                                        <th style="padding:2px 6px;">RMSD</th>
                                    </tr>
                                </thead>
                                <tbody>${{satirHtml}}</tbody>
                            </table>
                        </div>
                    `;
                    document.body.appendChild(kutu);
                }}
            }} catch (e) {{
                console.error("Docking 3D odak hatasi:", e);
            }}
        }}, 350);
        """
        html = html.replace("  });\n</script>", ek_js + "\n  });\n</script>", 1)

        self.sekmeler.setCurrentIndex(3)
        QTimer.singleShot(80, lambda: self._3d_html_yukle(html))


if __name__ == "__main__":
    app = QApplication(sys.argv)
    app.setDesktopFileName("biyoinformatik-asistani")
    app.setApplicationName("Biyoinformatik Asistanı")
    if os.path.exists(IKON_DOSYASI):
        app.setWindowIcon(QIcon(IKON_DOSYASI))
    app.setStyleSheet(STIL_SAYFASI)
    pencere = BiyoinformatikApp()
    pencere.show()
    sys.exit(app.exec())