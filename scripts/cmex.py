"""Add searchable text for this CMEX10 subset using pypdf 6.21.4."""
import sys
from pypdf import PdfReader, PdfWriter
from pypdf.generic import NameObject, DecodedStreamObject

# cmex10.pfb built-in encoding, in ascending code order.
codes=[0,1,2,3,4,5,12,16,17,18,19,20,21,32,33,34,35,48,49,64,65,80,81,82,88,89,90,101,104,105,112]
names="""parenleftbig parenrightbig bracketleftbig bracketrightbig floorleftbig
floorrightbig vextendsingle parenleftBig parenrightBig parenleftbigg parenrightbigg
bracketleftbigg bracketrightbigg parenleftBigg parenrightBigg bracketleftBigg
bracketrightBigg parenlefttp parenrighttp parenleftbt parenrightbt summationtext producttext integraltext summationdisplay
productdisplay integraldisplay tildewide bracketleftBig bracketrightBig radicalbig"""
text="()[]⌊⌋|()()[]()[]⎛⎞⎝⎠∑∏∫∑∏∫˜[]√"
rows=''.join(f'<{k:02X}> <{ord(g):04X}>\n' for k,g in zip(codes,text,strict=True))
mapping=f"""/CIDInit /ProcSet findresource begin
12 dict begin
begincmap
/CIDSystemInfo << /Registry (Adobe) /Ordering (UCS) /Supplement 0 >> def
/CMapName /CMEX10-UCS def
/CMapType 2 def
1 begincodespacerange
<00> <FF>
endcodespacerange
{len(codes)} beginbfchar
{rows}endbfchar
endcmap
CMapName currentdict /CMap defineresource pop
end
end
"""
def apply(source, destination):
    out=PdfWriter(clone_from=PdfReader(source,strict=True))
    seen=set()
    for page in out.pages:
        for ref in page['/Resources']['/Font'].values():
            f=ref.get_object()
            if not f['/BaseFont'].endswith('+CMEX10') or ref.idnum in seen:
                continue
            if '/Encoding' in f or '/ToUnicode' in f or f['/Subtype']!='/Type1':
                raise ValueError('Unexpected encoding')
            actual=str(f['/FontDescriptor']['/CharSet']).strip('/').split('/')
            if actual!=names.split() or (f['/FirstChar'],f['/LastChar'])!=(0,112):
                raise ValueError(actual)
            cmap=DecodedStreamObject()
            cmap.set_data(mapping.encode('ascii'))
            f[NameObject('/ToUnicode')]=out._add_object(cmap)
            seen.add(ref.idnum)
            print('CMEX10 codes',codes)
    if not seen:
        raise ValueError('Expected CMEX10')
    with open(destination,'xb') as file:
        out.write(file)

if __name__=='__main__':
    apply(*sys.argv[1:])
