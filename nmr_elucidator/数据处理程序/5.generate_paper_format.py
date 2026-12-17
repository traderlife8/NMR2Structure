# -*- coding: utf-8 -*-
"""把归属表整理为论文三线表格式 (参考 表格格式.PNG)。

规则:
- 原始 Excel 只读不改; 输出保存到 ...汇总（65个）格式处理 文件夹,
  文件名与原文件相同 (不加后缀);
- 每张 sheet 取 No. / δH / δC / type, 合并前的 δC、type 两列不再保留,
  合并为第三列 'δC, type' (如 '37.8, t', δC 按原数字格式保留一位小数;
  δC 与 type 都为空的行, 该列留空);
- 输出三列 (No. | δH | δC, type) 按行数平分为左右两部分, 中间空一列,
  共 7 列: A/B/C 左半, D 空列, E/F/G 右半; 右半表头与左半相同;
  两边行数最多相差 2 行 (不区分奇偶): 平分点若落在 α/β (a/b) 两行之间,
  则把这一对一起放到右边 (如 clxh64 的 24a、24b 都在右半);
- 列宽自适应每列内容最长的单元格 (按 Times New Roman 16 号实测宽度),
  保证所有内容单行完整显示;
- 三线表: 顶线、底线为加粗横线 (thick), 表头下为横线 (medium,
  左右两部分各画一条, 中间空列处断开);
- 字体 Times New Roman 16 号, 左对齐、垂直居中; No. 列的 α/β 斜体、
  O 斜体及表头 δ 斜体 / H、C 下标 / J 斜体均保留;
- sheet 名只保留化合物编号 (如 clxh64、clxh63A、clxh138B);
- 处理时校验并汇总输出一个 校验.log: 无 δH 的行 type 必须为 s;
  δC 与 type 缺一列 (错位, 拼接后出现 '数字, ' 或 ', type') 也记录在 log;
  No. 数字后带 α/β (a/b) 时 type 必须为 t (CH2 第二行 δC/type 全空不报);
  type=t 必须在 a/α 行, b/β 行的 δC/type 列必须留空;
- 所有 sheet 的表格还会依次插入 论文表头.docx 的中英文表头模板下 (表头中的
  clxh21 替换为 sheet 名), 三线表 7 列 (左 3 列 + 空隙 + 右 3 列), 小五
  Times New Roman, 另存为 论文表头_格式处理.docx, 原模板不改。

用法:
  python 5.generate_paper_format.py                    # 只处理目录中第一个文件 (审核用)
  python 5.generate_paper_format.py --all              # 处理目录中所有文件
  python 5.generate_paper_format.py --file 文件名或路径
  python 5.generate_paper_format.py --all --fill-page   # (默认) Word 表格占满页面宽度,
                                                        # 多余宽度平均分给 6 个有内容的列
  python 5.generate_paper_format.py --all --fit-content # Word 列宽仅按内容自适应
"""
import argparse
import copy
import glob
import os
import re
import zipfile
from decimal import Decimal, ROUND_HALF_UP
from xml.etree import ElementTree as ET
from xml.sax.saxutils import escape as xml_escape

from openpyxl import Workbook
from openpyxl.cell.rich_text import CellRichText, TextBlock
from openpyxl.cell.text import InlineFont
from openpyxl.styles import Alignment, Border, Font, Side
from docx import Document
from docx.enum.table import WD_ALIGN_VERTICAL, WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Pt
from docx.text.paragraph import Paragraph

try:
    from PIL import ImageFont
except ImportError:                      # 无 Pillow 时退回字符数估算
    ImageFont = None

FOLDER = r'Y:\LXH数据处理\毕业论文\2026.12.03_新化合物核磁数据归属表汇总（65个）'
OUT_FOLDER = r'Y:\LXH数据处理\毕业论文\2026.12.03_新化合物核磁数据归属表汇总（65个）格式处理'
TEMPLATE_DOCX = r'Y:\LXH数据处理\毕业论文\论文表头.docx'
OUTPUT_DOCX = r'Y:\LXH数据处理\毕业论文\论文表头_格式处理.docx'
DOCX_FONT_SIZE = 10.5              # 五号, 以最长表 (clxh19) 恰好占满一页为准
DOCX_CELL_SLACK_CM = 0.14          # 左右单元格边距 0.06 + 余量 0.08
NS_MAIN = '{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
NS_REL = '{http://schemas.openxmlformats.org/officeDocument/2006/relationships}'

FONT = Font(name='Times New Roman', size=16)
ALIGN = Alignment(horizontal='left', vertical='center')
THICK = Side(style='thick', color='FF000000')
MEDIUM = Side(style='medium', color='FF000000')
BORDER_HDR = Border(top=THICK, bottom=MEDIUM)
BORDER_HDR_BLANK = Border(top=THICK)
BORDER_BOTTOM = Border(bottom=THICK)
BUILTIN_FMTS = {
    0: 'General', 1: '0', 2: '0.00', 3: '#,##0', 4: '#,##0.00',
    9: '0%', 10: '0.00%', 11: '0.00E+00', 49: '@',
}
# 合并表头 δC, type: δ 斜体、C 下标、", type" 正体
COMBINED_HDR_RUNS = [('δ', True, False, None),
                     ('C', False, False, 'subscript'),
                     (', type', False, False, None)]


def xml_unescape(s):
    return (s.replace('&lt;', '<').replace('&gt;', '>')
             .replace('&quot;', '"').replace('&apos;', "'")
             .replace('&amp;', '&'))


def load_sheet_paths(zf):
    """返回 [(sheet名, zip内路径)]。"""
    wb = ET.fromstring(zf.read('xl/workbook.xml'))
    rels = ET.fromstring(zf.read('xl/_rels/workbook.xml.rels'))
    rmap = {r.get('Id'): r.get('Target') for r in rels}
    out = []
    for sh in wb.find(NS_MAIN + 'sheets'):
        rid = sh.get(NS_REL + 'id')
        tgt = rmap[rid].lstrip('/')
        if not tgt.startswith('xl/'):
            tgt = 'xl/' + tgt
        out.append((sh.get('name'), tgt))
    return out


def _rpr_flags_from_attrs(attrs):
    italic = bool(re.search(r'<i(?=[\s/>])', attrs)) and 'val="0"' not in attrs
    bold = bool(re.search(r'<b(?=[\s/>])', attrs)) and 'val="0"' not in attrs
    vm = re.search(r'<vertAlign[^>]*val="([^"]+)"', attrs)
    return italic, bold, (vm.group(1) if vm else None)


def parse_runs_fragment(frag):
    """从 <si>/<is> 片段解析 runs: [(text, italic, bold, vertAlign)]。"""
    frag = re.sub(r'<phoneticPr[^>]*/>', '', frag)
    runs = []
    for rm in re.finditer(r'<r>(.*?)</r>', frag, re.S):
        seg = rm.group(1)
        rprm = re.search(r'<rPr>(.*?)</rPr>', seg, re.S)
        rpr = rprm.group(1) if rprm else ''
        tm = re.search(r'<t[^>]*>(.*?)</t>', seg, re.S)
        txt = xml_unescape(tm.group(1)) if tm else ''
        runs.append((txt,) + _rpr_flags_from_attrs(rpr))
    if not runs:
        for tm in re.finditer(r'<t[^>]*>(.*?)</t>', frag, re.S):
            runs.append((xml_unescape(tm.group(1)), False, False, None))
    return ''.join(r[0] for r in runs), runs


def parse_si_elem(si):
    runs = []
    for child in si:
        tag = child.tag.split('}')[-1]
        if tag == 't':
            runs.append((child.text or '', False, False, None))
        elif tag == 'r':
            rpr = child.find(NS_MAIN + 'rPr')
            italic = bold = False
            vert = None
            if rpr is not None:
                for sub in rpr:
                    stag = sub.tag.split('}')[-1]
                    val = sub.get('val')
                    if stag == 'i' and val not in ('0', 'false'):
                        italic = True
                    elif stag == 'b' and val not in ('0', 'false'):
                        bold = True
                    elif stag == 'vertAlign':
                        vert = val
            t = child.find(NS_MAIN + 't')
            runs.append((((t.text or '') if t is not None else ''),
                         italic, bold, vert))
    return ''.join(r[0] for r in runs), runs


def load_shared_strings(zf):
    if 'xl/sharedStrings.xml' not in zf.namelist():
        return []
    root = ET.fromstring(zf.read('xl/sharedStrings.xml'))
    return [parse_si_elem(si) for si in root.findall(NS_MAIN + 'si')]


def load_num_formats(zf):
    """返回 cellXfs 各 style 索引对应的数字格式代码。"""
    root = ET.fromstring(zf.read('xl/styles.xml'))
    custom = {}
    nf = root.find(NS_MAIN + 'numFmts')
    if nf is not None:
        for n in nf.findall(NS_MAIN + 'numFmt'):
            custom[int(n.get('numFmtId'))] = n.get('formatCode')
    out = []
    xfs = root.find(NS_MAIN + 'cellXfs')
    if xfs is not None:
        for xf in xfs.findall(NS_MAIN + 'xf'):
            fid = int(xf.get('numFmtId', '0'))
            out.append(custom.get(fid, BUILTIN_FMTS.get(fid, 'General')))
    return out


def decimal_places(code):
    s = re.sub(r'"[^"]*"', '', code)
    s = re.sub(r'\\.', '', s)
    s = re.sub(r'\[[^\]]*\]', '', s)
    m = re.search(r'\.(0+)', s)
    return len(m.group(1)) if m else 0


def format_number(v, code):
    """按原单元格数字格式 (实际数据均为 0.0_ ) 格式化数字, 四舍五入。"""
    dec = decimal_places(code)
    q = Decimal(str(v)).quantize(Decimal(1).scaleb(-dec), rounding=ROUND_HALF_UP)
    return f'{q:.{dec}f}'


CELL_RE = r'<c r="([A-Z]+)\d+"([^>]*?)(?:/>|>(.*?)</c>)'


def parse_row_cells(row_xml, sst):
    """返回 {列字母: {'value': 值, 'runs': runs 或 None, 'style': 样式索引}}。"""
    out = {}
    for m in re.finditer(CELL_RE, row_xml, re.S):
        col, attrs, body = m.group(1), m.group(2), m.group(3)
        if col not in ('A', 'B', 'C', 'D'):
            continue
        sm = re.search(r'\bs="(\d+)"', attrs)
        style = int(sm.group(1)) if sm else 0
        tm = re.search(r'\bt="([^"]+)"', attrs)
        t = tm.group(1) if tm else None
        val, runs = None, None
        if body is not None:
            if t == 'inlineStr':
                im = re.search(r'<is>(.*?)</is>', body, re.S)
                if im:
                    val, runs = parse_runs_fragment(im.group(1))
            else:
                vm = re.search(r'<v>(.*?)</v>', body, re.S)
                if vm:
                    raw = vm.group(1)
                    if t == 's':
                        idx = int(raw)
                        if idx < len(sst):
                            val, runs = sst[idx]
                        else:
                            val = ''
                    elif t in ('str', 'e', 'b'):
                        val = xml_unescape(raw)
                    else:
                        try:
                            val = float(raw)
                        except ValueError:
                            val = xml_unescape(raw)
        out[col] = {'value': val, 'runs': runs, 'style': style}
    return out


ROW_OPEN_RE = re.compile(r'<row\b[^>]*?(?:/>|>)')


def to_text(val):
    if val is None:
        return ''
    if isinstance(val, float):
        return str(int(val)) if val.is_integer() else str(val)
    return str(val)


def read_sheet_rows(xml, sst, numfmts, sheet_name, warnings):
    """读取表头 δH 与数据行, 返回 (header_h_runs, [(no, h, combined)])。"""
    ds = xml.find('<sheetData>')
    de = xml.find('</sheetData>')
    if ds == -1 or de == -1:
        return ('δH, mult. (J)', None), []
    part = xml[ds + len('<sheetData>'):de]
    header_h = ('δH, mult. (J)', None)
    rows = []
    pos = 0
    expected_r = 2
    while True:
        m = ROW_OPEN_RE.search(part, pos)
        if not m:
            break
        open_tag = m.group(0)
        if open_tag.endswith('/>'):
            break
        end = part.find('</row>', m.end())
        if end == -1:
            break
        end += len('</row>')
        row_xml = part[m.start():end]
        pos = end
        r = re.search(r'\br="(\d+)"', open_tag)
        r = int(r.group(1)) if r else 0
        cells = parse_row_cells(row_xml, sst)
        if r == 1:
            b = cells.get('B')
            if b and b['value'] not in (None, ''):
                header_h = (to_text(b['value']), b['runs'])
            continue
        if r > expected_r:
            break                                  # 行号不连续: 表尾的零散批注/杂项, 数据已结束
        if not cells or all(cells.get(c, {}).get('value') in (None, '')
                            for c in ('A', 'B', 'C', 'D')):
            break                                  # 空行: 数据结束
        expected_r += 1

        a = cells.get('A', {})
        b = cells.get('B', {})
        c = cells.get('C', {})
        d = cells.get('D', {})

        no_txt = to_text(a.get('value'))
        h_txt = to_text(b.get('value'))
        no_runs = a.get('runs') if not isinstance(a.get('value'), float) else None
        h_runs = b.get('runs') if not isinstance(b.get('value'), float) else None

        c_val = c.get('value')
        if c_val is None or (isinstance(c_val, str) and c_val.strip() == ''):
            c_txt = ''
        elif isinstance(c_val, (float, int)):
            fmt = 'General'
            st = c.get('style', 0)
            if st < len(numfmts):
                fmt = numfmts[st]
            c_txt = format_number(c_val, fmt)
        else:
            c_txt = str(c_val).strip()
            warnings.append(f'{sheet_name} 行{r}: δC 列非数值 {c_val!r}')

        d_val = d.get('value')
        d_txt = '' if d_val is None else str(d_val).strip()

        if not c_txt and not d_txt:
            combined = ''
        else:
            combined = f'{c_txt}, {d_txt}'

        # ---- 校验检查 (问题写入 log) ----
        tag = f"sheet {sheet_name!r} 第{r}行 (No.={no_txt or '空'}):"
        # 1) 没有 δH 的行, type 必须为 s
        if not h_txt.strip() and d_txt != 's':
            warnings.append(
                f"{tag} [无δH] δH为空但 type={d_txt or '空'!r}, 应为 's'")
        # 2) δC 与 type 不在同一行 (错位): 拼接后为 '数字, ' 或 ', type'
        if (c_txt == '') != (d_txt == ''):
            warnings.append(
                f"{tag} [δC/type错位] δC={c_txt or '空'!r}, "
                f"type={d_txt or '空'!r}, 拼接为 {combined!r}")
        # 3) No. 数字后带 α/β (a/b) 时, type 必须为 t
        #    (δC/type 都为空的 CH2 第二行属正常留空, 不报)
        if (re.search(r"\d[\u2032']*[\u03b1\u03b2aAbB]$", no_txt)
                and not (c_txt == '' and d_txt == '')
                and d_txt != 't'):
            warnings.append(
                f"{tag} [α/β应为t] No.{no_txt} 带 α/β/a/b 后缀, "
                f"但 type={d_txt or '空'!r}, 应为 't'")
        # 4) t 类型必须对应在 a/α 所在的行; b/β 行的 δC/type 列必须留空
        ends_a = re.search(r"\d[\u2032']*[aA\u03b1]$", no_txt)
        ends_b = re.search(r"\d[\u2032']*[bB\u03b2]$", no_txt)
        if d_txt == 't' and not ends_a:
            warnings.append(
                f"{tag} [t应在a/α行] No.{no_txt} 的 type='t', "
                f"但 No. 不以 a/α 结尾")
        if ends_b and (c_txt != '' or d_txt != ''):
            warnings.append(
                f"{tag} [b/β行应留空] No.{no_txt} 为 b/β 行, "
                f"但 δC={c_txt or '空'!r}, type={d_txt or '空'!r}, 应均为空")

        rows.append({
            'no': (no_txt, no_runs),
            'h': (h_txt, h_runs),
            'combined': combined,
        })
    return header_h, rows


def split_rows(rows):
    """按行数平分为左右两半, 两边最多相差 2 行 (不区分总行数奇偶)。
    平分点若恰好落在 α/β (a/b) 两行中间 (右半第一行 combined 为空,
    是上一行的 CH2 续行), 则把该对两行一起放到右边 (左减 1、右加 1),
    使两边行数相差最多 2 行。
    """
    n = len(rows)
    if n == 0:
        return [], []
    k = (n + 1) // 2
    if k < n and rows[k]['combined'] == '':
        k -= 1                       # 平分点落在 α/β 两行间: 整对放到右边
    return rows[:k], rows[k:]


def compound_name(sheet_name):
    """从 sheet 名提取化合物编号, 如 'clxh64解析归属表1' -> 'clxh64'。"""
    m = re.search(r'clxh\s*\d+[A-Za-z]?', sheet_name, re.I)
    if m:
        return re.sub(r'\s+', '', m.group(0))
    return sheet_name.strip()


def is_rich(runs):
    if not runs:
        return False
    return len(runs) > 1 or any(r[1] or r[2] or r[3] for r in runs)


def write_value(cell, data):
    """写普通字符串或保留斜体/下标的富文本。data 为 str 或 (flat, runs)。"""
    if isinstance(data, tuple):
        flat, runs = data
    else:
        flat, runs = data, None
    if is_rich(runs):
        blocks = []
        for txt, italic, bold, vert in runs:
            if not txt:
                continue
            kw = {'rFont': 'Times New Roman', 'sz': 16, 'family': 1}
            if italic:
                kw['i'] = True
            if bold:
                kw['b'] = True
            if vert:
                kw['vertAlign'] = vert
            blocks.append(TextBlock(InlineFont(**kw), txt))
        cell.value = CellRichText(*blocks)
    else:
        cell.value = flat
    cell.font = FONT
    cell.alignment = ALIGN


_MEASURE_FONT = None


def _get_measure_font():
    """Times New Roman 16 号 (96 DPI 下约 22px) 用于测量文本像素宽度。"""
    global _MEASURE_FONT
    if _MEASURE_FONT is None:
        _MEASURE_FONT = False
        if ImageFont is not None:
            try:
                _MEASURE_FONT = ImageFont.truetype(
                    r'C:\Windows\Fonts\times.ttf', 22)
            except OSError:
                _MEASURE_FONT = False
    return _MEASURE_FONT


def text_width_px(s):
    if not s:
        return 0.0
    f = _get_measure_font()
    if f:
        try:
            return float(f.getlength(s))
        except Exception:
            pass
    return len(s) * 11.0


def auto_col_width(texts):
    """按列内最长文本计算列宽 (Excel 列宽单位≈7px/字符), 留少量边距。"""
    px = max((text_width_px(t) for t in texts if t), default=0.0)
    width = (px + 14) / 7.0
    return round(max(6.0, width), 2)


def blank_col_width_excel():
    """中间空列宽度 = 三个数字宽度 (TNR 16 号实测, 换算 Excel 列宽单位)。"""
    px = text_width_px('000')
    return round(max(1.5, (px - 5.0) / 7.0), 2)


def _flat_text(data):
    if isinstance(data, tuple):
        return data[0] or ''
    return '' if data is None else str(data)


def build_sheet(wb, title, header_h, rows):
    ws = wb.create_sheet(title=title)
    ws.sheet_view.showGridLines = False      # 三线表不显示默认网格线
    left, right = split_rows(rows)
    nrows = max(len(left), len(right))
    last_row = nrows + 1
    col_texts = {c: [] for c in 'ABCEFG'}

    # 表头: A/B/C 左半, D 空列, E/F/G 右半
    header_c = ('δC, type', COMBINED_HDR_RUNS)
    for col in ('A', 'E'):
        c = ws[f'{col}1']
        write_value(c, 'No.')
        c.border = BORDER_HDR
        col_texts[col].append('No.')
    for col in ('B', 'F'):
        c = ws[f'{col}1']
        write_value(c, header_h)
        c.border = BORDER_HDR
        col_texts[col].append(_flat_text(header_h))
    for col in ('C', 'G'):
        c = ws[f'{col}1']
        write_value(c, header_c)
        c.border = BORDER_HDR
        col_texts[col].append(_flat_text(header_c))
    ws['D1'].border = BORDER_HDR_BLANK

    for i in range(nrows):
        r = i + 2
        if i < len(left):
            row = left[i]
            for col, idx, key in (('A', 1, 'no'), ('B', 2, 'h'), ('C', 3, 'combined')):
                write_value(ws.cell(r, idx), row[key])
                col_texts[col].append(_flat_text(row[key]))
        if i < len(right):
            row = right[i]
            for col, idx, key in (('E', 5, 'no'), ('F', 6, 'h'), ('G', 7, 'combined')):
                write_value(ws.cell(r, idx), row[key])
                col_texts[col].append(_flat_text(row[key]))
        ws.row_dimensions[r].height = 21

    # 底线: 整行 7 列 (含空白列 D), 形成贯通表格的加粗横线
    for col in ('A', 'B', 'C', 'D', 'E', 'F', 'G'):
        cell = ws[f'{col}{last_row}']
        cell.border = BORDER_BOTTOM

    for col in 'ABCEFG':
        ws.column_dimensions[col].width = auto_col_width(col_texts[col])
    ws.column_dimensions['D'].width = blank_col_width_excel()
    ws.row_dimensions[1].height = 22.95
    return ws, len(left), len(right)


def process_file(src, dst):
    print(f'处理: {os.path.basename(src)}', flush=True)
    warnings = []
    wb_out = Workbook()
    wb_out.remove(wb_out.active)
    used_titles = set()
    sheets_data = []
    with zipfile.ZipFile(src) as zf:
        sst = load_shared_strings(zf)
        numfmts = load_num_formats(zf)
        for name, path in load_sheet_paths(zf):
            raw = zf.read(path).decode('utf-8')
            header_h, rows = read_sheet_rows(raw, sst, numfmts, name, warnings)
            title = compound_name(name)
            base = title
            i = 2
            while title in used_titles:
                title = f'{base}_{i}'
                i += 1
            used_titles.add(title)
            sheets_data.append({
                'title': title, 'header_h': header_h, 'rows': rows,
            })
            _, nl, nr = build_sheet(wb_out, title, header_h, rows)
            print(f'  {name!r} -> sheet {title!r}: 数据 {len(rows)} 行 '
                  f'(左 {nl} / 右 {nr})', flush=True)
    wb_out.save(dst)
    tag = os.path.basename(src)
    warnings = [f'{tag}: {w}' for w in warnings]
    for w in warnings:
        print('  校验问题:', w)
    print(f'已保存: {dst}', flush=True)
    return warnings, sheets_data


def _set_docx_run_font(run, italic=False, bold=False, vert=None,
                       size=DOCX_FONT_SIZE):
    run.font.name = 'Times New Roman'
    run.font.size = Pt(size)
    rPr = run._element.get_or_add_rPr()
    rFonts = rPr.get_or_add_rFonts()
    rFonts.set(qn('w:ascii'), 'Times New Roman')
    rFonts.set(qn('w:hAnsi'), 'Times New Roman')
    rFonts.set(qn('w:eastAsia'), '宋体')
    rFonts.set(qn('w:cs'), 'Times New Roman')
    if italic:
        run.font.italic = True
    if bold:
        run.font.bold = True
    if vert == 'subscript':
        run.font.subscript = True
    elif vert == 'superscript':
        run.font.superscript = True


def _add_docx_content(paragraph, data, size=DOCX_FONT_SIZE):
    if isinstance(data, tuple):
        flat, runs = data
    else:
        flat, runs = data, None
    if is_rich(runs):
        for txt, italic, bold, vert in runs:
            if not txt:
                continue
            run = paragraph.add_run(txt)
            _set_docx_run_font(run, italic, bold, vert, size=size)
    else:
        run = paragraph.add_run('' if flat is None else str(flat))
        _set_docx_run_font(run, size=size)


def _set_paragraph_mark_font(p, size):
    """设置段落标记字体大小, 避免空单元格/空段落按默认 11pt 撑高行高。"""
    pPr = p._p.get_or_add_pPr()
    rPr = pPr.find(qn('w:rPr'))
    if rPr is None:
        rPr = OxmlElement('w:rPr')
        pPr.append(rPr)
    for tag in ('w:sz', 'w:szCs'):
        old = rPr.find(qn(tag))
        if old is not None:
            rPr.remove(old)
    sz = OxmlElement('w:sz')
    sz.set(qn('w:val'), str(int(round(size * 2))))
    rPr.append(sz)
    sz_cs = OxmlElement('w:szCs')
    sz_cs.set(qn('w:val'), str(int(round(size * 2))))
    rPr.append(sz_cs)


def _format_docx_paragraph(p, size=DOCX_FONT_SIZE):
    pf = p.paragraph_format
    pf.space_before = Pt(0)
    pf.space_after = Pt(0)
    pf.line_spacing = 1.0
    p.alignment = WD_ALIGN_PARAGRAPH.LEFT
    _set_paragraph_mark_font(p, size)
    # 取消对齐文档网格, 否则行高会被模板网格 (15.6pt) 固定撑大
    pPr = p._p.get_or_add_pPr()
    snap = pPr.find(qn('w:snapToGrid'))
    if snap is None:
        snap = OxmlElement('w:snapToGrid')
        snap.set(qn('w:val'), '0')
        idx = len(pPr)
        for i, child in enumerate(pPr):
            if child.tag in (qn('w:spacing'), qn('w:ind'), qn('w:jc'),
                             qn('w:rPr')):
                idx = i
                break
        pPr.insert(idx, snap)


_DOCX_MEASURE_FONTS = {}


def _get_docx_measure_font(size=DOCX_FONT_SIZE):
    """Word 表格字号放大 10 倍测量 (按 96 DPI), 返回 cm。"""
    if size not in _DOCX_MEASURE_FONTS:
        font = False
        if ImageFont is not None:
            try:
                font = ImageFont.truetype(
                    r'C:\Windows\Fonts\times.ttf', int(round(size * 96 / 72 * 10)))
            except OSError:
                font = False
        _DOCX_MEASURE_FONTS[size] = font
    return _DOCX_MEASURE_FONTS[size]


def docx_text_cm(s, size=DOCX_FONT_SIZE):
    if not s:
        return 0.0
    f = _get_docx_measure_font(size)
    if f:
        try:
            px10 = float(f.getlength(s)) / 10.0     # 实际字号下像素宽度
            return px10 * 2.54 / 96.0
        except Exception:
            pass
    return len(s) * 0.16 * size / DOCX_FONT_SIZE


def docx_col_width_cm(texts, size=DOCX_FONT_SIZE):
    """Word 列宽自适应: 该列最长内容宽度 + 单元格边距与少量余量。"""
    cm = max((docx_text_cm(t, size) for t in texts if t), default=0.0)
    return round(cm + DOCX_CELL_SLACK_CM, 2)


def docx_blank_col_width_cm(size=DOCX_FONT_SIZE):
    """中间空列宽度 = 三个数字宽度。"""
    return round(docx_text_cm('000', size), 2)


def table_font_size(nrows_with_header=0):
    """所有 Word 表格使用完全一致的字号 (五号), 不再按表行数缩放。"""
    return DOCX_FONT_SIZE


def _border_el(tag, val='single', sz=12):
    el = OxmlElement(f'w:{tag}')
    el.set(qn('w:val'), val)
    if val != 'none':
        el.set(qn('w:sz'), str(sz))
        el.set(qn('w:space'), '0')
        el.set(qn('w:color'), '000000')
    return el


def _setup_three_line_table(table, widths_cm):
    tbl = table._tbl
    tblPr = tbl.tblPr
    for tag in ('w:tblBorders', 'w:tblLayout', 'w:tblCellMar', 'w:jc'):
        old = tblPr.find(qn(tag))
        if old is not None:
            tblPr.remove(old)
    tblW = tblPr.find(qn('w:tblW'))
    if tblW is None:
        tblW = OxmlElement('w:tblW')
        tblPr.append(tblW)
    total_twips = int(round(sum(widths_cm) * 566.929))
    tblW.set(qn('w:type'), 'dxa')
    tblW.set(qn('w:w'), str(total_twips))

    look = tblPr.find(qn('w:tblLook'))

    def add_ordered(el):
        if look is not None:
            tblPr.insert(list(tblPr).index(look), el)
        else:
            tblPr.append(el)

    jc = OxmlElement('w:jc')
    jc.set(qn('w:val'), 'center')
    add_ordered(jc)

    borders = OxmlElement('w:tblBorders')
    borders.append(_border_el('top', sz=12))
    borders.append(_border_el('left', val='none'))
    borders.append(_border_el('bottom', sz=12))
    borders.append(_border_el('right', val='none'))
    borders.append(_border_el('insideH', val='none'))
    borders.append(_border_el('insideV', val='none'))
    add_ordered(borders)

    layout = OxmlElement('w:tblLayout')
    layout.set(qn('w:type'), 'fixed')
    add_ordered(layout)

    mar = OxmlElement('w:tblCellMar')
    for side, w in (('top', 0), ('left', 17), ('bottom', 0), ('right', 17)):
        el = OxmlElement(f'w:{side}')
        el.set(qn('w:w'), str(w))
        el.set(qn('w:type'), 'dxa')
        mar.append(el)
    add_ordered(mar)

    for i, w in enumerate(widths_cm):
        table.columns[i].width = Cm(w)
    for row in table.rows:
        trPr = row._tr.get_or_add_trPr()
        trPr.append(OxmlElement('w:cantSplit'))
        for i, cell in enumerate(row.cells):
            cell.width = Cm(widths_cm[i])


def _set_header_bottom_border(cell, sz=8):
    tcPr = cell._tc.get_or_add_tcPr()
    tcBorders = OxmlElement('w:tcBorders')
    tcBorders.append(_border_el('bottom', sz=sz))
    later = {qn(f'w:{t}') for t in (
        'shd', 'noWrap', 'tcMar', 'textDirection', 'tcFitText',
        'vAlign', 'hideMark')}
    idx = len(tcPr)
    for i, child in enumerate(tcPr):
        if child.tag in later:
            idx = i
            break
    tcPr.insert(idx, tcBorders)


def _add_sheet_table(doc, sheet, fill_page=True):
    header_h = sheet['header_h']
    left, right = split_rows(sheet['rows'])
    nrows = max(len(left), len(right))
    font_size = table_font_size(nrows + 1)

    def flat(v):
        return str(v[0]) if isinstance(v, tuple) else '' if v is None else str(v)

    def panel_widths(panel_rows):
        no_texts = ['No.'] + [flat(r['no']) for r in panel_rows]
        h_texts = [flat(header_h)] + [flat(r['h']) for r in panel_rows]
        c_texts = ['δC, type'] + [str(r['combined']) for r in panel_rows]
        return [docx_col_width_cm(no_texts, font_size),
                docx_col_width_cm(h_texts, font_size),
                docx_col_width_cm(c_texts, font_size)]

    widths_cm = (panel_widths(left)
                 + [docx_blank_col_width_cm(font_size)]
                 + panel_widths(right))
    if fill_page:
        sec = doc.sections[0]
        avail_cm = (sec.page_width - sec.left_margin - sec.right_margin) / 360000.0
        extra = avail_cm - sum(widths_cm)
        if extra > 0:
            add = extra / 6.0
            for i in (0, 1, 2, 4, 5, 6):
                widths_cm[i] += add

    table = doc.add_table(rows=nrows + 1, cols=7)
    _setup_three_line_table(table, widths_cm)

    header_data = {
        0: 'No.', 1: header_h, 2: ('δC, type', COMBINED_HDR_RUNS),
        4: 'No.', 5: header_h, 6: ('δC, type', COMBINED_HDR_RUNS),
    }
    for c_idx in range(7):
        cell = table.cell(0, c_idx)
        p = cell.paragraphs[0]
        _format_docx_paragraph(p, font_size)
        if c_idx in header_data:
            _add_docx_content(p, header_data[c_idx], font_size)
            _set_header_bottom_border(cell)
        cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER

    for i in range(nrows):
        r = i + 1
        if i < len(left):
            row = left[i]
            for cell_idx, key in ((0, 'no'), (1, 'h'), (2, 'combined')):
                p = table.cell(r, cell_idx).paragraphs[0]
                _format_docx_paragraph(p, font_size)
                _add_docx_content(p, row[key], font_size)
        if i < len(right):
            row = right[i]
            for cell_idx, key in ((4, 'no'), (5, 'h'), (6, 'combined')):
                p = table.cell(r, cell_idx).paragraphs[0]
                _format_docx_paragraph(p, font_size)
                _add_docx_content(p, row[key], font_size)
        for c_idx in range(7):
            cell = table.cell(r, c_idx)
            _format_docx_paragraph(cell.paragraphs[0], font_size)
            cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
    return table


def _replace_paragraph_text(paragraph, old, new):
    """跨 run 替换文本, 保留首 run 格式 (如 clxh + 21 分在两个 run)。"""
    runs = paragraph.runs
    if not runs:
        return
    texts = [r.text or '' for r in runs]
    full = ''.join(texts)
    if old not in full:
        return
    starts = []
    cur = 0
    for t in texts:
        starts.append(cur)
        cur += len(t)
    spans = []
    pos = 0
    while True:
        idx = full.find(old, pos)
        if idx == -1:
            break
        spans.append((idx, idx + len(old)))
        pos = idx + len(old)

    def span_at(abs_idx):
        for sp in spans:
            if sp[0] <= abs_idx < sp[1]:
                return sp
        return None

    new_texts = []
    for i, t in enumerate(texts):
        out = []
        j = 0
        while j < len(t):
            abs_idx = starts[i] + j
            sp = span_at(abs_idx)
            if sp is None:
                out.append(t[j])
                j += 1
            elif abs_idx == sp[0]:
                out.append(new)
                j = sp[1] - starts[i]
            else:
                j += 1
        new_texts.append(''.join(out))
    for run, nt in zip(runs, new_texts):
        run.text = nt


def _add_toc_field_paragraph(doc, anchor_p):
    """在 anchor_p 前插入一个 TOC 域段落 (Word 更新后生成可点击目录)。"""
    p = doc.add_paragraph()
    r1 = p.add_run()
    fld_begin = OxmlElement('w:fldChar')
    fld_begin.set(qn('w:fldCharType'), 'begin')
    fld_begin.set(qn('w:dirty'), 'true')
    r1._r.append(fld_begin)
    r2 = p.add_run()
    instr = OxmlElement('w:instrText')
    instr.set(qn('xml:space'), 'preserve')
    instr.text = ' TOC \\o "1-3" \\h \\z \\u '
    r2._r.append(instr)
    r3 = p.add_run()
    fld_sep = OxmlElement('w:fldChar')
    fld_sep.set(qn('w:fldCharType'), 'separate')
    r3._r.append(fld_sep)
    p.add_run('目录将在 Word 中自动更新')
    r5 = p.add_run()
    fld_end = OxmlElement('w:fldChar')
    fld_end.set(qn('w:fldCharType'), 'end')
    r5._r.append(fld_end)
    anchor_p.addprevious(p._p)


def _add_toc_title(doc, anchor_p):
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = p.add_run('目  录')
    run.font.size = Pt(14)
    run.font.bold = True
    rPr = run._element.get_or_add_rPr()
    rFonts = rPr.get_or_add_rFonts()
    rFonts.set(qn('w:ascii'), 'Times New Roman')
    rFonts.set(qn('w:hAnsi'), 'Times New Roman')
    rFonts.set(qn('w:eastAsia'), '宋体')
    anchor_p.addprevious(p._p)


def _mark_toc_heading(paragraph):
    """中文表头: 每页起始 (段前分页) 并加入目录大纲级别 1。"""
    paragraph.paragraph_format.page_break_before = True
    pPr = paragraph._p.get_or_add_pPr()
    outline = OxmlElement('w:outlineLvl')
    outline.set(qn('w:val'), '0')
    rPr = pPr.find(qn('w:rPr'))
    if rPr is not None:
        pPr.insert(list(pPr).index(rPr), outline)
    else:
        pPr.append(outline)


def _update_toc_with_word(doc_path):
    """用 Word 更新目录域, 生成带页码的可点击超链接目录。"""
    try:
        import win32com.client
    except ImportError:
        print('  提示: 未安装 pywin32, 请在 Word 中按 Ctrl+A、F9 更新目录')
        return False
    word = None
    d = None
    try:
        word = win32com.client.DispatchEx('Word.Application')
        word.Visible = False
        word.DisplayAlerts = 0
        d = word.Documents.Open(os.path.abspath(doc_path), False, False)
        d.Repaginate()
        if d.TablesOfContents.Count > 0:
            d.TablesOfContents(1).Update()
        d.Save()
        return True
    except Exception as e:
        print(f'  警告: 自动更新目录失败 ({e}), '
              f'打开 Word 后按 Ctrl+A、F9 更新目录')
        return False
    finally:
        try:
            if d is not None:
                d.Close(False)
        except Exception:
            pass
        try:
            if word is not None:
                word.Quit()
        except Exception:
            pass


def build_docx(all_sheets, fill_page=True):
    """把每个 sheet 的三线表插到 论文表头.docx 的表头模板下。"""
    if not all_sheets:
        return None
    doc = Document(TEMPLATE_DOCX)
    paras = doc.paragraphs
    if len(paras) < 2:
        raise RuntimeError(f'表头模板格式不符: {TEMPLATE_DOCX}')
    zh_orig, en_orig = paras[0], paras[1]
    zh_tpl = copy.deepcopy(zh_orig._p)     # 保留含 clxh21 的原始模板
    en_tpl = copy.deepcopy(en_orig._p)

    # 目录页: 标题 + TOC 域 (放在第一个中文表头之前)
    _add_toc_title(doc, zh_orig._p)
    _add_toc_field_paragraph(doc, zh_orig._p)

    anchor = en_orig._p
    first = True
    for sheet in all_sheets:
        if first:
            zh, en = zh_orig, en_orig
            first = False
        else:
            zh_el = copy.deepcopy(zh_tpl)
            en_el = copy.deepcopy(en_tpl)
            zh = Paragraph(zh_el, zh_orig._parent)
            en = Paragraph(en_el, en_orig._parent)
            anchor.addnext(zh_el)
            zh_el.addnext(en_el)
        _replace_paragraph_text(zh, 'clxh21', sheet['title'])
        _replace_paragraph_text(en, 'clxh21', sheet['title'])
        _mark_toc_heading(zh)
        table = _add_sheet_table(doc, sheet, fill_page=fill_page)
        en._p.addnext(table._tbl)
        anchor = table._tbl
    anchor.addnext(OxmlElement('w:p'))
    doc.save(OUTPUT_DOCX)
    _update_toc_with_word(OUTPUT_DOCX)
    print(f'已生成 Word 表格文档: {OUTPUT_DOCX} '
          f'(共 {len(all_sheets)} 个 sheet, 每页一张表)', flush=True)
    return OUTPUT_DOCX


def write_log(files, all_warnings):
    """所有文件共用同一个校验日志, 记录本次处理的所有问题。"""
    log_path = os.path.join(OUT_FOLDER, '校验.log')
    with open(log_path, 'w', encoding='utf-8-sig') as f:
        f.write(f'源目录: {FOLDER}\n')
        f.write(f'输出目录: {OUT_FOLDER}\n')
        f.write(f'处理文件数: {len(files)}\n')
        f.write('校验项:\n')
        f.write('  1) 没有δH的行, type 必须为 s;\n')
        f.write("  2) δC 与 type 必须同一行 (拼接后不应出现 '数字, ' 或 ', type');\n")
        f.write('  3) No. 数字后带 α/β (a/b) 时, 对应的 type 必须为 t;\n')
        f.write('  4) type=t 必须在 a/α 行, b/β 行的 δC/type 列必须留空.\n')
        if all_warnings:
            f.write(f'\n发现 {len(all_warnings)} 处问题:\n')
            for w in all_warnings:
                f.write(f'  - {w}\n')
        else:
            f.write('\n未发现上述问题.\n')
    print(f'校验日志: {log_path}', flush=True)
    return log_path


def main():
    ap = argparse.ArgumentParser(description='整理为论文三线表格式 (7 列左右分栏)')
    ap.add_argument('--all', action='store_true', help='处理目录中所有 Excel')
    ap.add_argument('--file', help='只处理指定文件 (文件名或完整路径)')
    wg = ap.add_mutually_exclusive_group()
    wg.add_argument(
        '--fill-page', dest='fill_page', action='store_true',
        help='Word 表格在列宽自适应内容的基础上占满页面宽度, '
             '多余宽度平均分到 6 个有内容的列 (默认)')
    wg.add_argument(
        '--fit-content', dest='fill_page', action='store_false',
        help='Word 列宽仅按内容自适应, 不拉伸到页面宽度')
    ap.set_defaults(fill_page=True)
    args = ap.parse_args()

    os.makedirs(OUT_FOLDER, exist_ok=True)
    if args.file:
        src = args.file
        if not os.path.isabs(src):
            src = os.path.join(FOLDER, src)
        files = [src]
    else:
        files = sorted(
            p for p in glob.glob(os.path.join(FOLDER, '*.xlsx'))
            if not os.path.basename(p).startswith('~$'))
        if not files:
            raise SystemExit(f'目录中没有可处理的 xlsx: {FOLDER}')
        if not args.all:
            files = files[:1]   # 默认只处理第一个, 审核通过后再用 --all

    all_warnings = []
    all_sheets = []
    for src in files:
        name = os.path.basename(src)          # 文件名不变, 不加后缀
        dst = os.path.join(OUT_FOLDER, name)
        warns, sheet_data = process_file(src, dst)
        all_warnings.extend(warns)
        all_sheets.extend(sheet_data)
    write_log(files, all_warnings)
    build_docx(all_sheets, fill_page=args.fill_page)


if __name__ == '__main__':
    main()
