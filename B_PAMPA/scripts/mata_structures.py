"""B_35. Locate structure evidence in the fixed public supplement, with assays masked.

Only physical PDF pages and allowlisted identifiers or chemical annotations leave
the parser. A co-mention neither identifies the parent nor verifies a single edit.
The small text fallback is specific to this one pinned supplement, not a PDF API.
"""
from functools import lru_cache
from io import BytesIO
import hashlib
import importlib
import json
from pathlib import Path
import re
import unicodedata
import zlib

import mata_inventory as source

PDF_SHA = "039a296700c3e9d447a3327e568804b1502b6fa36eb9acbc57693aaf0f9ff39a"
SIZE = 9105761
IDS = tuple("S"+str(k) for k in range(5,24))
ID = re.compile(r"(?<![A-Za-z0-9])([sS])\s?(2[0-3]|1[0-9]|[5-9])(?![A-Za-z0-9]|[.]\d)")
FIG = re.compile(r"\b(?:supplementa(?:ry|l)\s*)?fig(?:ure)?\.?\s*s?\s*11\b",re.I)
REF = re.compile(r"\b(?:fig(?:ure)?|tab(?:le)?|scheme|section|page)s?\.?\s*$",re.I)
LEX = {
    "linker":r"\b(?:linkers?|cross[- ]?linkers?|tether(?:ed|s)?)\b",
    "backbone":r"\bbackbone\b",
    "n_methyl":r"\bN[- ]?(?:Me\b|methyl\w*)|\bMeN\b",
    "methylation":r"\bmethylat\w*",
    "cyclization":r"\b(?:cycli[sz]\w*|cyclisation|macrocycl\w*)\b",
    "lactam":r"\b(?:macro)?lactam\w*",
    "head_to_tail":r"\bhead[- ]to[- ]tail\b",
    "thioether":r"\bthioether\w*",
    "disulfide":r"\bdisul(?:f|ph)ide\w*",
    "sequence":r"\bsequences?\b",
    "compound_17_delta":r"\b17\s*(?:[Δ∆δ]|delta\b)",
    "reference_structure":r"\b(?:parent|reference)\s+(?:peptide|compound|macrocycle)\b",
    "pampa_label":r"\bPAMPA\b",
}
TERMS = {name:re.compile(rx,re.I) for name,rx in LEX.items()}
AA = "Ala|Arg|Asn|Asp|Cys|Gln|Glu|Gly|His|Ile|Leu|Lys|Met|Phe|Pro|Ser|Thr|Trp|Tyr|Val|Abu|Nle|Orn|Aib|Hyp|Sar"
METHYL = re.compile(r"\b(?:N[- ]?(?:Me|methyl)|Me)[- (]*("+AA+r")\b",re.I)
RES = r"(?:D-)?(?:N-?Me-?)?(?:"+AA+r")"
CHAIN = re.compile(r"(?<![a-zA-Z])"+RES+r"(?:\s*-\s*"+RES+r"){3,21}(?![a-zA-Z-])")
SHORT = re.compile(r"(?i:\bsequence\s*[:=]\s*|\bcyclo\s*\()([ARNDCQEGHILKMFPSTWYV]{5,22})(?![A-Za-z])")
R = rb"(\d+)\s+\d+\s+R\b"


def _stream(obj):
    m = re.search(rb"\bstream\r?\n",obj)
    if not m:
        return b""
    d,raw = obj[:m.start()],obj[m.end():].rsplit(b"endstream",1)[0]
    if b"/FlateDecode" in d or re.search(rb"/Fl\b",d):
        dec = zlib.decompressobj()
        raw = dec.decompress(raw, 16*1024**2)
        if not dec.eof:
            raise ValueError("partial stream")
    elif b"/Filter" in d:
        return b""
    return raw


def _objects(pdf):
    marks = list(re.finditer(rb"(?<!\S)(\d+)\s+\d+\s+obj\b",pdf))
    if not marks or len(marks)>50000:
        raise ValueError("object table unavailable")
    objects = {}
    for k,m in enumerate(marks):
        tail = marks[k+1].start() if k+1<len(marks) else len(pdf)
        obj = pdf[m.end():tail].rsplit(b"endobj",1)[0]
        objects[int(m[1])] = obj
    for obj in list(objects.values()):
        if not re.search(rb"/Type\s*/ObjStm\b",obj[:1024]):
            continue
        first = int(re.search(rb"/First\s+(\d+)",obj[:1024])[1])
        content = _stream(obj)
        index = [int(v) for v in content[:first].split()]
        for j in range(0,len(index),2):
            end = first+index[j+3] if j+3<len(index) else len(content)
            objects.setdefault(index[j],content[first+index[j+1]:end])
    return objects


def _ref(d,key):
    m = re.search(rb"/"+key+rb"\s+"+R,d)
    return int(m[1]) if m else None


def _page_order(objects):
    # Recover physical order only from the tree. Do not substitute object numbers.
    catalog = next(d for d in objects.values() if re.search(rb"/Type\s*/Catalog\b",d[:1024]))
    seen = set()
    def descend(key,res):
        if key in seen or len(seen)>5000:
            raise ValueError("page tree")
        seen.add(key)
        d = objects[key]
        if b"/Resources" in d:
            res = objects.get(_ref(d,b"Resources"),d)
        if re.search(rb"/Type\s*/Page\b",d):
            yield d,res
            return
        kid_array = objects.get(_ref(d,b"Kids"),d.partition(b"/Kids")[2])
        children = re.search(rb"\[([^\]]+)\]",kid_array)[1]
        for n in re.findall(R,children):
            yield from descend(int(n),res)
    root = _ref(catalog,b"Pages")
    result = list(descend(root,b""))
    count = re.search(rb"/Count\s+(\d+)",objects[root])
    if not result or (count and len(result)!=int(count[1])):
        raise ValueError("page count")
    return result


def _cmap(raw):
    values = {}
    for block in re.findall(rb"beginbfchar(.*?)endbfchar",raw,re.S):
        for code,dest in re.findall(rb"<([\da-fA-F]+)>\s*<([\da-fA-F]+)>",block):
            values[bytes.fromhex(code.decode())] = bytes.fromhex(dest.decode()).decode("utf-16-be","replace")
    for block in re.findall(rb"beginbfrange(.*?)endbfrange",raw,re.S):
        for lo,hi,dest in re.findall(rb"<(\w+)>\s*<(\w+)>\s*(<\w+>|\[[^\]]+\])",block):
            n = int(hi,16)-int(lo,16)+1
            if n<1 or n>8192:
                continue
            codes = re.findall(rb"<(\w+)>",dest)
            if dest.startswith(b"<"):
                codes = [format(int(codes[0],16)+j,"0"+str(len(codes[0]))+"x") for j in range(n)]
            for j,c in enumerate(codes[:n]):
                code = (int(lo,16)+j).to_bytes(len(lo)//2,"big")
                hexstr = c if isinstance(c,str) else c.decode()
                values[code] = bytes.fromhex(hexstr).decode("utf-16-be","replace")
    return values


def _literal(token):
    if token.startswith(b"<"):
        body = b"".join(token[1:-1].split())
        return bytes.fromhex((body+(b"0" if len(body)%2 else b"")).decode())
    def replace(m):
        val = m[1]
        if val[:1] in b"01234567":
            return bytes([int(val,8)&255])
        return {b"n":b"\n",b"t":b" ",b"r":b"\n",b"f":b" ",b"b":b" "}.get(val,val)
    return re.sub(rb"\\([0-7]{1,3}|.)",replace,re.sub(rb"\\(?:\r\n?|\n)",b"",token[1:-1]),flags=re.S)


TOKEN = re.compile(rb"/([^\s/<>\[\]()]+)\s+[.\d+-]+\s+Tf\b"
                   rb"|(<[\da-fA-F\s]+>|\((?:\\.|[^\\()])*\))"
                   rb"|(\b(?:Td|TD|Tm|ET)\b|T\*|(?<!\d)-[1-9]\d{2,}(?!\d))",re.S)


def _builtin(pdf):
    objects = _objects(pdf)
    @lru_cache(maxsize=512)
    def font(key):
        ref = _ref(objects.get(key,b""),b"ToUnicode")
        cmap = _cmap(_stream(objects[ref])) if ref in objects else {}
        return cmap,sorted({len(k) for k in cmap},reverse=True)
    def get_text(d,res):
        resources = objects.get(_ref(res,b"Font"),res)
        fonts = dict(re.findall(rb"/([^\s/<>\[\]()]+)\s+"+R,resources))
        cmap,widths = {},[]
        words = []
        for m in TOKEN.finditer(d):
            if m[1]:
                cmap,widths = font(int(fonts.get(m[1],0)))
            elif m[2]:
                data = _literal(m[2])
                if not cmap:
                    words.append(data.decode("cp1252","replace"))
                    continue
                pos = 0
                while pos<len(data):
                    for width in widths:
                        key = data[pos:pos+width]
                        if key in cmap:
                            words.append(cmap[key])
                            pos += width
                            break
                    else:
                        words.append(" ")
                        pos += 1
            else:
                words.append(" ")
        return "".join(words)
    pages = []
    for d,res in _page_order(objects):
        single = _ref(d,b"Contents")
        stream = objects.get(single,b"")
        if stream.lstrip().startswith(b"["):
            refs = re.findall(R,stream)
        elif single:
            refs = [single]
        else:
            refs = re.findall(R,d.partition(b"/Contents")[2].split(b"]",1)[0])
        text = []
        for item in refs:
            # Only text within BT/ET qualifies. Embedded images are never read.
            body = _stream(objects[int(item)])
            text.extend(re.findall(rb"\bBT\b(.*?)\bET\b",body,re.S))
        pages.append(get_text(b" ET ".join(text),res))
    return pages


def _extract(raw,engine):
    if engine=="text_streams":
        return _builtin(raw)
    reader = importlib.import_module(engine)
    if engine=="pymupdf":
        with reader.open(stream=raw,filetype="pdf") as doc:
            return [page.get_text("text") for page in doc]
    return [page.extract_text() or "" for page in reader.PdfReader(BytesIO(raw),strict=False).pages]


def _normalize(text):
    text = unicodedata.normalize("NFKC",text).replace("\u00ad","")
    text = re.sub(r"[‐‑‒–—−]","-",text)
    return " ".join(text.split())


def _tags(text):
    return "|".join(key for key,rx in TERMS.items() if rx.search(text))


def _hits(text):
    for match in ID.finditer(text):
        start,end = match.span()
        before = text[max(0,start-38):start]
        # S11 is also a figure number. Flag headings, citations and page labels.
        if REF.search(before):
            continue
        if match[1]=="S" and (len(text)-end<4 or start<4):
            continue
        yield "S"+match[2],start,end


def _probe(raw):
    best = None
    errors = []
    for engine in ("pypdf","pymupdf","PyPDF2","text_streams"):
        try:
            pages = [_normalize(s) for s in _extract(raw,engine)]
            if not pages or not any(pages):
                raise ValueError("empty")
            # Structural locators alone decide which text engine to retain.
            figure = [i for i,t in enumerate(pages) if FIG.search(t)]
            labels = {key for t in pages for key,_,_ in _hits(t)}
            score = (bool(figure),len(labels),sum(bool(t) for t in pages))
            if best is None or score>best[0]:
                best = score,engine,pages
            if figure and len(labels)==len(IDS):
                break
        except ImportError:
            continue
        except Exception as exc:
            errors.append(dict(engine=engine,issue=type(exc).__name__))
    if best is None:
        return "none",[],errors
    return best[1],best[2],errors


def _index(pages):
    page_index,context = [],[]
    fig_pages = [i for i,t in enumerate(pages,1) if FIG.search(t)]
    by_id = {key:[] for key in IDS}
    for number,text in enumerate(pages,1):
        hits = list(_hits(text))
        close = any(abs(page-number)<=1 for page in fig_pages)
        if close or hits or TERMS["compound_17_delta"].search(text):
            label = "|".join(key for key in IDS if any(k==key for k,_,_ in hits))
            page_index.append(dict(page=number,fig11_mention=number in fig_pages,
                near_fig11_mention=close,possible_ids=label,terms=_tags(text)))
        for key,start,end in hits:
            # Restrict each window to half the gap to its nearest ID when possible.
            # No free text, page image, assay value or compound-by-assay call is serialized.
            i = len(by_id[key])
            if i>=40:
                continue
            left = max(0,start-96)
            right = min(len(text),end+96)
            nearby = [(a,b) for _,a,b in hits if a<right and b>left and a!=start]
            for a,b in nearby:
                if a<start:
                    left = max(left,(b+start)//2)
                else:
                    right = min(right,(end+a)//2)
            window = text[left:right]
            residues = sorted({m.group(1).title() for m in METHYL.finditer(window)})
            # A literal sequence is accepted only as a short chemical token chain
            # or a strictly alphabetic sequence after a sequence/closure prefix.
            chains = [re.sub(r"\s+","",m[0]) for m in CHAIN.finditer(window)]
            chains += [m[1] for m in SHORT.finditer(window)]
            entry = dict(compound=key,page=number,occurrence=i+1,fig11_mention=number in fig_pages,
                         lower_s=text[start]=="s",near_other_ids=bool(nearby),
                         terms=_tags(window),nme_residue_tokens="|".join(residues),
                         possible_sequence="|".join(chains[:2]))
            by_id[key].append(entry)
            context.append(entry)
    ids = []
    for j,key in enumerate(IDS):
        records = by_id[key]
        loc = sorted({r["page"] for r in records})
        ids.append(dict(compound=key,source_cell=chr(ord("E")+j)+"4",
            possible_pages="|".join(map(str,loc)),lowercase_mentions=sum(r["lower_s"] for r in records),
            fig11_mentions=sum(r["fig11_mention"] for r in records),
            sequence_contexts=sum(bool(r["possible_sequence"]) for r in records),
            nme_contexts=sum(bool(r["nme_residue_tokens"]) for r in records),
            assignment="manual_review" if records else "not_located"))
    return page_index,ids,context,fig_pages


def main(out:Path,threads:int=1):
    out = Path(out)
    engine,errors,issue,pages = "none",[],None,[]
    verified = False
    try:
        file = source.DATA/source.NAMES["pdf"]
        if (not file.is_file() or file.is_symlink() or file.stat().st_size!=SIZE
                or file.resolve()!=Path(__file__).resolve().parents[1]/"data/raw/mata_2026"/file.name):
            raise ValueError("unexpected attachment")
        raw = file.read_bytes()
        if hashlib.sha256(raw).hexdigest()!=PDF_SHA:
            raise ValueError("digest")
        verified = True
        engine,pages,errors = _probe(raw)
    except Exception as exc:
        issue = type(exc).__name__
    page_index,ids,context,fig_pages = _index(pages)
    source.save_rows(out/"mata_structure_pages.csv",
        ["page","fig11_mention","near_fig11_mention","possible_ids","terms"],page_index)
    source.save_rows(out/"mata_structure_ids.csv",list(ids[0]),ids)
    source.save_rows(out/"mata_structure_context.csv",
        ["compound","page","occurrence","fig11_mention","lower_s","near_other_ids","terms",
         "nme_residue_tokens","possible_sequence"],context)
    located = sum(bool(row["possible_pages"]) for row in ids)
    result = dict(status="OK" if verified and fig_pages and located else "REVIEW",
                  pdf_verified=verified,engine=engine,pages=len(pages),fig11_pages=fig_pages,
                  possible_ids=located,expected_ids=len(IDS),assay_labels_used=0,validated_panels=0)
    info = dict(**result,expected_pdf_sha256=PDF_SHA,doi=source.DOI,issue=issue,reader_issues=errors,
        interpretation="Search aids only. An ID can be a figure, page or other reference. "
            "Neighboring chemical terms are unverified. Diagrams may be absent from the text layer. "
            "Page numbers start at one in PDF order. The source cells refer to the B34 FigS11 layout.",
        next_check="Confirm the exact parent, closure, linker, full stereochemistry and isolated "
            "backbone change for each proposed pair before considering eligibility. Keep assays masked.",
        manual="If text extraction is incomplete, search Supplementary Figure 11 in "
            "data/raw/mata_2026/"+source.NAMES["pdf"])
    (out/"mata_structure_status.json").write_text(json.dumps(info,indent=2)+"\n",encoding="utf-8")
    print("B_MATA_STRUCTURE_{status} engine={engine} possible_ids={possible_ids}/19 validated_panels=0".format(
        **result),flush=True)
    return result
