"""Only verified Duke T200 XY text and Carterra XY workbook layouts."""
from pathlib import Path
import csv,json,zipfile,re,shutil
import struct
from xml.etree import ElementTree as ET
import pandas as pd
import numpy as np
from .workflow import dump,sha


MAX_WORKBOOK_BYTES = 64 * 1024 * 1024
MAX_XML_BYTES = 32 * 1024 * 1024
MAX_CELLS = 2_000_000
MAX_ROWS = 100_000


class _WorkbookTree(ET.TreeBuilder):
    def __init__(self):
        super().__init__()
        self.nodes = 0
        self.depth = 0

    def doctype(self, name, public_id, system_id):
        raise ValueError("Workbook DTD declarations are not supported")

    def start(self, tag, attrs):
        self.nodes += 1
        self.depth += 1
        if self.nodes > 1_250_000 or self.depth > 64:
            raise ValueError("Workbook XML exceeds structural limits")
        return super().start(tag, attrs)

    def end(self, tag):
        self.depth -= 1
        return super().end(tag)


def _check_directory(stream):
    # Bound central-directory parsing before ZipFile constructs a ZipInfo per entry.
    # These instrument workbooks fit the single-disk, non-ZIP64 OOXML layout.
    size = stream.seek(0, 2)
    if size > MAX_WORKBOOK_BYTES:
        raise ValueError("Workbook exceeds the compressed size limit")
    stream.seek(max(0, size - (65535 + 22 + 20)))
    tail = stream.read()
    end = tail.rfind(b"PK\x05\x06")
    if end < 0 or end + 22 > len(tail):
        raise ValueError("Missing workbook ZIP directory")
    disk, first_disk, on_disk, count, length, offset, comment = struct.unpack_from("<4H2IH", tail, end + 4)
    if (disk or first_disk or on_disk != count or count > 10_000 or length > 2 * 1024 * 1024
            or end + 22 + comment != len(tail) or offset + length != size - 22 - comment
            or tail[max(0, end - 20):end].startswith(b"PK\x06\x07")):
        raise ValueError("Workbook exceeds supported ZIP directory limits")


def workbook_rows(path):
    # Transitional and strict OOXML both occur in the pinned public exports.
    with Path(path).open("rb") as stream:
        _check_directory(stream)
        with zipfile.ZipFile(stream) as archive:
            return _sheet_rows(archive)


def _sheet_rows(archive):
    members = archive.infolist()
    if len(members) > 10_000 or sum(m.file_size for m in members) > MAX_WORKBOOK_BYTES:
        raise ValueError("Workbook exceeds archive limits")
    if any(m.compress_type not in (zipfile.ZIP_STORED, zipfile.ZIP_DEFLATED) for m in members):
        raise ValueError("Unsupported workbook compression method")
    if len({m.filename for m in members}) != len(members):
        raise ValueError("Duplicate workbook ZIP member")

    def xml(name):
        if archive.getinfo(name).file_size > MAX_XML_BYTES:
            raise ValueError("Workbook XML exceeds the expanded size limit")
        with archive.open(name) as stream:
            return ET.parse(stream, parser=ET.XMLParser(target=_WorkbookTree())).getroot()

    strings = []
    if 'xl/sharedStrings.xml' in archive.namelist():
        for item in xml('xl/sharedStrings.xml'):
            strings.append(''.join(n.text or '' for n in item.iter() if n.tag.rsplit('}', 1)[-1] == 't'))
    rows = []
    allocated = 0
    for row in xml('xl/worksheets/sheet1.xml').iter():
        if row.tag.rsplit('}', 1)[-1] != 'row':
            continue
        if len(rows) >= MAX_ROWS:
            raise ValueError("Workbook exceeds the row limit")
        cells = {}
        for cell in row:
            if cell.tag.rsplit('}', 1)[-1] != 'c':
                continue
            ref = re.fullmatch(r'([A-Z]{1,3})([1-9][0-9]{0,6})', cell.get('r', ''))
            if not ref or int(ref[2]) > 1_048_576:
                raise ValueError("Invalid workbook cell reference")
            column = 0
            for letter in ref[1]:
                column = column * 26 + ord(letter) - 64
            if column > 16_384 or column in cells:
                raise ValueError("Invalid or duplicate workbook column")
            value = next((v.text for v in cell if v.tag.rsplit('}', 1)[-1] == 'v'), None)
            if cell.get('t') == 's' and value is not None:
                index = int(value)
                if not 0 <= index < len(strings):
                    raise ValueError("Invalid workbook shared string index")
                value = strings[index]
            elif cell.get('t') == 'inlineStr':
                value = ''.join(n.text or '' for n in cell.iter() if n.tag.rsplit('}', 1)[-1] == 't')
            cells[column] = value
        width = max(cells, default=0)
        allocated += width
        if allocated > MAX_CELLS:
            raise ValueError("Workbook exceeds the cumulative cell limit")
        rows.append([cells.get(i) for i in range(1, width + 1)])
    return rows


def import_surface(manifest,output):
    src=Path(manifest).resolve();m=json.loads(src.read_text());out=Path(output).resolve()
    allowed={'layout','file','source','time_source','curves'}
    if set(m)!=allowed:raise ValueError('Declare layout, file, source, time_source and curves only')
    if m['layout'] not in ('duke_t200_xy_text','duke_carterra_xy_workbook'):raise ValueError('Unsupported export layout; provide a real sample before adding another parser')
    if not all(isinstance(m[k],str) and m[k].strip() for k in ('source','time_source')):raise ValueError('Sources for export and injection times required')
    path=(src.parent/m['file']).resolve()
    if m['layout']=='duke_t200_xy_text':
        with path.open(encoding='latin1',newline='') as f:rows=list(csv.reader(f,delimiter='\t'))
        header=rows[0];data=rows[1:]
    else:
        rows=workbook_rows(path)
        if len(rows)<4 or rows[2][:2]!=['X','Y']:raise ValueError('Expected verified Carterra X/Y row 3')
        header=rows[1];data=rows[3:]
    if not isinstance(m['curves'],list) or not m['curves']:raise ValueError('Declare every selected column pair')
    if m['layout'] == 'duke_carterra_xy_workbook' and len(data) * len(m['curves']) > MAX_CELLS:
        raise ValueError("Selected workbook pairs exceed the processing limit")
    output_rows=[];ids=set();pairs=set()
    for c in m['curves']:
        keys={'pair_index','curve_id','sample_id','experiment_id','fit_group_id','concentration_M','association_start_s','dissociation_start_s','response_unit'}
        if set(c)!=keys:raise ValueError('Each trace needs explicit identity, pair index, molarity, response unit and injection times')
        if c['curve_id'] in ids:raise ValueError('Duplicate curve identity')
        ids.add(c['curve_id']);idx=c['pair_index']
        if type(idx)is not int or idx<0 or 2*idx+1>=len(header):raise ValueError('Invalid zero-based column pair')
        if idx in pairs:raise ValueError('A source trace cannot be duplicated as another curve')
        pairs.add(idx)
        if m['layout']=='duke_carterra_xy_workbook' and rows[2][2*idx:2*idx+2]!=['X','Y']:raise ValueError('Selected Carterra columns must be an X/Y pair')
        if m['layout']=='duke_t200_xy_text' and not (str(header[2*idx]).endswith('_X') and str(header[2*idx+1]).endswith('_Y') and str(header[2*idx])[:-2]==str(header[2*idx+1])[:-2]):raise ValueError('Expected matched T200 X/Y headers')
        a,b,conc=[float(c[k]) for k in ('association_start_s','dissociation_start_s','concentration_M')]
        if not np.isfinite([a,b,conc]).all() or b<=a or conc<=0:raise ValueError('Invalid declared times/concentration')
        for row in data:
            xvalue=row[2*idx] if len(row)>2*idx else None
            yvalue=row[2*idx+1] if len(row)>2*idx+1 else None
            if xvalue in (None,'') and yvalue in (None,''):continue
            if xvalue in (None,'') or yvalue in (None,''):raise ValueError('Unpaired missing time/response; no silent observation exclusion')
            t,y=float(row[2*idx]),float(row[2*idx+1])
            if not np.isfinite([t,y]).all():raise ValueError('Nonfinite export values')
            output_rows.append({k:c[k] for k in ('curve_id','sample_id','experiment_id','fit_group_id','response_unit')}|dict(time=t,time_unit='s',response=y,concentration=conc,concentration_unit='M',association_start=a,dissociation_start=b,phase='baseline' if t<a else 'association' if t<b else 'dissociation'))
    if out.exists():raise FileExistsError('Choose a new import directory')
    out.mkdir(parents=True);(out/'original').mkdir();shutil.copy2(path,out/'original'/path.name);pd.DataFrame(output_rows).to_csv(out/'data.csv',index=False)
    dump(out/'import_manifest.json',dict(m,source_copy='original/'+path.name,source_sha256=sha(path),data_sha256=sha(out/'data.csv'),selected_column_labels={c['curve_id']:header[2*c['pair_index']:2*c['pair_index']+2] for c in m['curves']},automatic_phase_detection=False))
    dump(out/'config.template.json',{'analysis_type':'binding_kinetics','input':'data.csv','source':m['source'],'provenance':'import_manifest.json','assay':{'one_to_one_supported':None,'independent_cycles':None,'concentration_known':None,'rationale':''}})
    return out
