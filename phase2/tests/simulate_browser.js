// ทดสอบตรรกะ JavaScript ในหน้า GENBANK_DOWNLOADER.html โดยไม่ต้องต่ออินเทอร์เน็ต
// รันด้วย:  node tests/simulate_browser.js   (ต้องมี node ติดตั้งอยู่)
// จำลองการทำงานของโค้ดในหน้าเว็บ โดยแทนที่ fetch ด้วยข้อมูลปลอม
// เพื่อตรวจว่าตรรกะการสร้าง URL การแยก XML และการสร้าง CSV ทำงานถูกต้อง
const fs = require('fs');
let html = fs.readFileSync(require('path').join(__dirname,'..','GENBANK_DOWNLOADER.html'),'utf8');
let js = html.slice(html.indexOf('<script>')+8, html.lastIndexOf('</script>'));

// --- DOM จำลอง ---
const store = {email:{value:'test@x.ac.th'}, apikey:{value:''}, maxlen:{value:'20000'},
  log:{textContent:'',scrollTop:0,scrollHeight:0}, fill:{style:{}}, status:{textContent:''},
  bar:{}, after:{style:{}}, test:{}, start:{}, save:{}, stop:{}};
global.document = {
  getElementById: id => store[id] || (store[id]={style:{},value:'',textContent:''}),
  createElement: () => ({click(){}, set href(v){}, set download(v){}}),
};
global.alert = m => console.log('ALERT:', m);
global.Blob = class { constructor(a){ this.parts=a; this.size=a.join('').length; } };
global.URL = { createObjectURL: () => 'blob:x' };

const FAKE_XML_SEARCH = `<?xml version="1.0"?><eSearchResult><Count>3</Count>
<WebEnv>NCID_TEST</WebEnv><QueryKey>1</QueryKey></eSearchResult>`;
const FAKE_XML_FETCH = `<?xml version="1.0"?><GBSet>
<GBSeq><GBSeq_primary-accession>AB1</GBSeq_primary-accession>
<GBSeq_accession-version>AB1.1</GBSeq_accession-version>
<GBSeq_length>658</GBSeq_length>
<GBSeq_definition>Ansonia inthanon COI gene, partial cds</GBSeq_definition>
<GBSeq_organism>Ansonia inthanon</GBSeq_organism>
<GBSeq_create-date>01-JAN-2020</GBSeq_create-date>
<GBSeq_references><GBReference><GBReference_journal>Zootaxa 123</GBReference_journal>
<GBReference_pubmed>999</GBReference_pubmed></GBReference></GBSeq_references>
<GBSeq_feature-table><GBFeature><GBFeature_key>source</GBFeature_key><GBFeature_quals>
<GBQualifier><GBQualifier_name>country</GBQualifier_name><GBQualifier_value>Thailand: Chiang Mai</GBQualifier_value></GBQualifier>
<GBQualifier><GBQualifier_name>lat_lon</GBQualifier_name><GBQualifier_value>18.5 N 98.5 E</GBQualifier_value></GBQualifier>
<GBQualifier><GBQualifier_name>specimen_voucher</GBQualifier_name><GBQualifier_value>THNHM:1</GBQualifier_value></GBQualifier>
</GBFeature_quals></GBFeature></GBSeq_feature-table>
<GBSeq_sequence>acgtacgtac</GBSeq_sequence></GBSeq>
<GBSeq><GBSeq_primary-accession>AB2</GBSeq_primary-accession>
<GBSeq_length>3000000</GBSeq_length>
<GBSeq_definition>Ansonia inthanon chromosome 1</GBSeq_definition>
<GBSeq_organism>Ansonia inthanon</GBSeq_organism></GBSeq>
</GBSet>`;

const calls = [];
global.fetch = async (url, opts) => {
  if (opts !== undefined) throw new Error('ส่งอ็อบเจกต์เข้า fetch — ผิด!');
  calls.push(url);
  const body = url.includes('esearch') ? FAKE_XML_SEARCH : FAKE_XML_FETCH;
  return { ok:true, text: async () => body };
};

// DOMParser อย่างง่ายด้วย regex (พอสำหรับตรวจตรรกะ)
const { DOMParser } = (()=>{
  try { return require(require('path').join(__dirname,'minidom.js')); } catch(e){ return {}; }
})();
if (!DOMParser){ console.log('ไม่มีไลบรารี XML — ข้ามการทดสอบส่วนแยก XML'); }
global.DOMParser = DOMParser;

eval(js + '\nglobal.__getRows = () => rows;');

(async () => {
  store.test.onclick();
  await new Promise(r => setTimeout(r, 4000));
  console.log('\n--- URL ที่เรียก ---');
  calls.forEach(u => console.log(' ', u.slice(0,150)));
  const bad = calls.filter(u => !u.startsWith('https://eutils.ncbi.nlm.nih.gov/'));
  console.log('URL ที่ผิดโดเมน:', bad.length);
  console.log('มี term ที่เข้ารหัสถูกต้อง:', calls[0].includes('%5BOrganism%5D'));
  console.log('มีตัวกรอง SLEN:', calls[0].includes('SLEN'));
  console.log('\n--- log ---');
  console.log(store.log.textContent);

  console.log('--- เรคคอร์ดที่สกัดได้ ---');
  const rows = global.__getRows();
  console.log(JSON.stringify(rows, null, 1));
  const r = rows[0];
  const t = (c,m) => console.log((c?'PASS ':'FAIL ')+m);
  t(rows.length===1, 'ตัดเรคคอร์ดที่ยาวเกินเพดานออก (เหลือ 1 จาก 2)');
  t(r.accession==='AB1', 'accession');
  t(r.length_bp===658, 'length_bp เป็นตัวเลข');
  t(r.country_raw==='Thailand: Chiang Mai', 'อ่าน country จาก qualifier');
  t(r.lat_lon_raw==='18.5 N 98.5 E', 'อ่าน lat_lon');
  t(r.voucher_raw==='THNHM:1', 'อ่าน specimen_voucher');
  t(r.pubmed_id==='999', 'อ่าน pubmed');
  t(r.is_unpublished==='False', 'ตรวจสถานะตีพิมพ์');
  t(r.organism_raw==='Ansonia inthanon', 'organism');
  t((r.sequence||'').length>0, 'เก็บลำดับนิวคลีโอไทด์');

  // ทดสอบการสร้าง CSV
  let saved=null;
  global.Blob = class { constructor(a){ saved=a.join(''); this.size=saved.length; } };
  store.save.onclick();
  const lines = saved.replace(/^\ufeff/,'').split('\n');
  console.log('--- CSV ---');
  console.log(lines[0]); console.log(lines[1]);
  t(lines.length===2, 'CSV มีหัวตาราง + 1 แถว');
  t(lines[0].split(',').length===14, 'มี 14 คอลัมน์');
  t(lines[1].includes('"Ansonia inthanon COI gene, partial cds"')
    || lines[1].includes('Ansonia inthanon COI gene'), 'คอลัมน์ definition ถูกต้อง');
})();
