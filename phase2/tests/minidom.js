// DOMParser อย่างง่ายสำหรับทดสอบ รองรับเฉพาะรูปแบบ XML ที่ NCBI ส่งมา
function parse(xml){
  function collect(tag, scope){
    const out=[]; const re=new RegExp('<'+tag+'(?:\\s[^>]*)?>([\\s\\S]*?)<\\/'+tag+'>','g');
    let m; while((m=re.exec(scope))) out.push(m[1]);
    return out;
  }
  function node(inner){
    return {
      _s: inner,
      textContent: inner.replace(/<[^>]+>/g,'').trim(),
      getElementsByTagName(t){ return collect(t, inner).map(node); }
    };
  }
  return node(xml);
}
class DOMParser { parseFromString(s){ return parse(s); } }
module.exports = { DOMParser };
