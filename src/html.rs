//! `PREFIX.html`: the result page, built only from `PREFIX.json` and its report part
//! (`PREFIX.report.json`). One self-contained file (fonts embedded), German and English to switch,
//! light and dark, print with page numbers.
use serde_json::{Value, json};

use crate::report::{DOI, REPO, eps};

/// Author ORCID, as in CITATION.cff and the software report.
pub const ORCID: &str = "0009-0001-3351-1179";
const FONT400: &[u8] = include_bytes!("fonts/plex-mono-400.woff2");
const FONT500: &[u8] = include_bytes!("fonts/plex-mono-500.woff2");

fn esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;").replace('"', "&quot;")
}

fn b64(d: &[u8]) -> String {
    const A: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut o = String::with_capacity(d.len() / 3 * 4 + 4);
    for c in d.chunks(3) {
        let n = (c[0] as u32) << 16 | (*c.get(1).unwrap_or(&0) as u32) << 8 | *c.get(2).unwrap_or(&0) as u32;
        for i in 0..4 {
            o.push(if i <= c.len() { A[(n >> (18 - 6 * i) & 63) as usize] as char } else { '=' });
        }
    }
    o
}

const CSS: &str = r#"
:root{--bg:#FAF9F5;--surface:#FFFFFF;--fg:#141413;--mut:#3F3E38;--soft-fg:#6E6C63;--line:#D8D5C7;--hair:rgba(216,213,199,.78);--acc:#a88600;--acc-t:#7A5A16;--ok:#248A3D;--okdot:#34C759;--warn:#8a6e00;--soft:#F2F0E8;--f1:#C2410C;--f2:#9A7400;--f3:#4D7C0F;--f4:#0E7490;--shadow:0 1px 2px rgba(20,20,19,.04),0 10px 28px rgba(20,20,19,.055);--r:14px;--ease:cubic-bezier(.22,.61,.36,1)}
@media (prefers-color-scheme:dark){:root{--bg:#1B1A19;--surface:#201F1E;--fg:#ECEBE6;--mut:#BCB9B0;--soft-fg:#A8A59C;--line:#383736;--hair:#383736;--acc-t:#D4AE5C;--ok:#30D158;--okdot:#30D158;--warn:#E38B69;--soft:#262524;--f1:#FB8A5C;--f2:#E3B341;--f3:#9BCB5A;--f4:#4FC3D9;--shadow:0 1px 2px rgba(0,0,0,.28),0 12px 30px rgba(0,0,0,.3)}}
@font-face{font-family:'IBM Plex Mono';font-weight:400;font-style:normal;font-display:swap;src:url(data:font/woff2;base64,F400) format('woff2')}
@font-face{font-family:'IBM Plex Mono';font-weight:500;font-style:normal;font-display:swap;src:url(data:font/woff2;base64,F500) format('woff2')}
*{box-sizing:border-box}
html{-webkit-text-size-adjust:100%}
body{margin:0;background:var(--bg);color:var(--fg);font:400 14px/1.6 'IBM Plex Mono',ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;-webkit-font-smoothing:antialiased}
.bar{position:sticky;top:0;z-index:5;background:color-mix(in srgb,var(--bg) 82%,transparent);-webkit-backdrop-filter:saturate(180%) blur(18px);backdrop-filter:saturate(180%) blur(18px);border-bottom:1px solid var(--hair)}
.bar-in{max-width:1000px;margin:0 auto;padding:12px 24px;display:flex;align-items:center;justify-content:space-between;gap:16px}
.brand{font-weight:500;letter-spacing:.02em;font-size:13px}.brand i{font-style:normal;color:var(--acc-t)}
.seg{display:inline-flex;background:var(--soft);border:1px solid var(--hair);border-radius:999px;padding:3px;gap:2px}
.seg button,.seg label{font:inherit;font-size:12px;font-weight:500;background:none;border:0;border-radius:999px;color:var(--soft-fg);padding:5px 14px;cursor:pointer;transition:background 140ms var(--ease),color 140ms var(--ease)}
.seg button:hover,.seg label:hover{color:var(--fg)}
body:has(#L-de:checked) nav.lang label[for=L-de],body:has(#L-en:checked) nav.lang label[for=L-en],body:has(#T-r:checked) nav.tabs label[for=T-r],body:has(#T-d:checked) nav.tabs label[for=T-d]{background:var(--surface);color:var(--fg);box-shadow:0 1px 2px rgba(20,20,19,.12)}
main{max-width:1000px;margin:0 auto;padding:40px 24px 64px}
input.sw{position:absolute;opacity:0;width:1px;height:1px;pointer-events:none}body:has(#L-de:checked) main.l-en,body:has(#L-en:checked) main.l-de{display:none}
body:has(#T-r:checked) section.tab-d,body:has(#T-d:checked) section.tab-r{display:none}body:has(input.sw:focus-visible) .seg{outline:2px solid var(--acc);outline-offset:2px}
.eyebrow{font-size:12px;font-weight:500;letter-spacing:.1em;text-transform:uppercase;color:var(--acc-t);margin-bottom:8px}
h1{font-size:30px;line-height:1.2;font-weight:500;margin:0;letter-spacing:-.01em}
h2{font-size:12px;font-weight:500;letter-spacing:.1em;text-transform:uppercase;color:var(--soft-fg);margin:40px 0 12px}
nav.tabs{margin:28px 0 4px}
.ruo{font-size:11px;font-weight:500;letter-spacing:.06em;text-transform:uppercase;color:var(--acc-t);border:1px solid color-mix(in srgb,var(--acc) 40%,transparent);border-radius:999px;display:inline-block;padding:3px 12px;margin:0 0 22px}
.head{display:grid;grid-template-columns:repeat(4,1fr);gap:1px;margin-top:22px;background:var(--hair);border:1px solid var(--hair);border-radius:var(--r);box-shadow:var(--shadow);overflow:hidden}
.head div{padding:12px 16px;background:var(--surface);min-width:0}.head div.w2{grid-column:span 2}
.head span{display:block;font-size:11px;letter-spacing:.06em;text-transform:uppercase;color:var(--soft-fg)}.head b{display:block;font-weight:500;font-size:13px;margin-top:3px;overflow-wrap:anywhere}.head b span.nw{display:inline-block;max-width:100%;box-sizing:border-box;padding-left:2ch;text-indent:-2ch;font-size:inherit;letter-spacing:normal;text-transform:none;color:inherit;margin:0}
.cards{display:grid;grid-template-columns:repeat(4,1fr);gap:14px;margin-top:28px}
.card{background:var(--surface);border:1px solid var(--hair);border-radius:var(--r);padding:18px 18px 16px;box-shadow:var(--shadow)}
.card b{display:block;font-size:26px;line-height:1.15;font-weight:500;letter-spacing:-.01em}
.card span{display:block;margin-top:6px;color:var(--soft-fg);font-size:12px;line-height:1.4}
.card.w b{color:var(--warn)}
.panel{background:var(--surface);border:1px solid var(--hair);border-radius:var(--r);box-shadow:var(--shadow);padding:6px 20px;overflow-x:auto}
.panel.fig{padding:16px 20px 10px}
table{width:100%;border-collapse:collapse}
th{font-weight:500;text-align:left;color:var(--soft-fg);font-size:11px;letter-spacing:.06em;text-transform:uppercase;border-bottom:1px solid var(--line);padding:12px 12px 10px 0}
td{border-bottom:1px solid var(--hair);padding:11px 12px 11px 0;vertical-align:top}
tr:last-child td{border-bottom:0}
td.g{font-weight:500;white-space:nowrap}
table.mx td,table.mx th{text-align:center;padding:10px 8px}table.mx th{text-transform:none;font-size:12px}table.mx td:first-child,table.mx th:first-child{text-align:left}
table.mx td.hit{outline:2px solid var(--acc);outline-offset:-3px;border-radius:6px}table.mx td.hit.unc{outline-style:dashed}
table.mx .dx{display:block;color:var(--soft-fg)}table.mx .dx.on{color:var(--fg);font-weight:500}table.mx2{margin-top:18px;border-top:1px solid var(--line)}table.mx small{display:block;font-size:11px;font-weight:400;color:var(--soft-fg)}
td.n,th.n{text-align:right;white-space:nowrap}.panel+.panel{margin-top:12px}th:last-child,td:last-child{padding-right:0}
tr.absent td{color:var(--soft-fg)}tr.absent td.g{font-weight:400}
.copies{display:grid;grid-template-columns:repeat(auto-fill,minmax(min(19em,100%),1fr));gap:6px 28px}
.full{display:block;color:var(--soft-fg);font-size:12px}
.nm{white-space:nowrap;font-weight:500;letter-spacing:.01em}.nm .gn{color:var(--soft-fg);font-weight:400}
.fd{-webkit-print-color-adjust:exact;print-color-adjust:exact}
.fd.k1{color:var(--f1)}.fd.k2{color:var(--f2)}.fd.k3{color:var(--f3)}
.fd.off{color:var(--soft-fg);font-weight:400}
.note{color:var(--soft-fg);font-size:12px;line-height:1.55}
.warn{color:var(--warn)}
.ok{color:var(--ok)}
a{color:var(--acc-t);text-decoration:none}a:hover{text-decoration:underline}
.alert{margin:22px 0 0;padding:12px 16px;border-radius:var(--r);background:color-mix(in srgb,var(--acc) 12%,var(--surface));border:1px solid color-mix(in srgb,var(--acc) 40%,transparent);font-size:12px;line-height:1.55}
.kv{color:var(--mut);font-size:12px;margin:10px 0}
.kv b{color:var(--fg);font-weight:500}
ul.find{list-style:none;padding:0;margin:0}ul.find li{padding:10px 0;border-bottom:1px solid var(--hair);font-size:13px}ul.find li:last-child{border-bottom:0}
.lv{display:inline-block;width:8px;height:8px;border-radius:50%;margin-right:10px;border:1px solid var(--okdot);vertical-align:1px;-webkit-print-color-adjust:exact;print-color-adjust:exact}.lv.certain{background:var(--okdot)}.lv.partial{background:linear-gradient(90deg,var(--okdot) 50%,transparent 50%)}.lv.none{border-color:var(--line)}
details{background:var(--surface);border:1px solid var(--hair);border-radius:var(--r);margin:0 0 10px;padding:0 20px;box-shadow:0 1px 2px rgba(20,20,19,.04);transition:box-shadow 220ms var(--ease)}
details[open]{box-shadow:var(--shadow);padding-bottom:12px}
summary{cursor:pointer;list-style:none;padding:14px 0;display:flex;align-items:baseline;gap:12px;flex-wrap:wrap}summary::-webkit-details-marker{display:none}
summary:after{content:'';margin-left:auto;width:7px;height:7px;border-right:1.5px solid var(--soft-fg);border-bottom:1.5px solid var(--soft-fg);transform:rotate(-45deg);transition:transform 220ms var(--ease);align-self:center}
details[open] summary:after{transform:rotate(45deg)}
summary b{font-weight:500;min-width:6em}summary .c{color:var(--soft-fg);font-size:12px}
h4.ah{font-size:12px;font-weight:500;letter-spacing:.1em;text-transform:uppercase;color:var(--acc-t);margin:18px 0 2px;padding-top:12px;border-top:1px solid var(--hair)}details h4.ah:first-of-type{border-top:0;padding-top:0}
.legend{background:var(--surface);border:1px solid var(--hair);border-radius:var(--r);box-shadow:var(--shadow);padding:16px 20px 6px;margin:0 0 14px;overflow-x:auto}.legend .note{margin:2px 0 10px}.legend h3{font-size:12px;font-weight:500;letter-spacing:.06em;text-transform:uppercase;color:var(--soft-fg);margin:0 0 6px}
.alist{font-size:12px;color:var(--mut);margin:4px 0 10px;overflow-wrap:anywhere}.alist b{color:var(--fg);font-weight:500}
svg{-webkit-print-color-adjust:exact;print-color-adjust:exact;display:block;max-width:100%;height:auto;overflow:visible}
svg text{font-family:'IBM Plex Mono',ui-monospace,monospace}
@media (max-width:720px){.panel svg:not(.fdia){min-width:640px;max-width:none}}
svg.fdia{margin:6px 0 10px}
svg.fdia .fn{font:500 18px 'IBM Plex Mono',ui-monospace,monospace;fill:var(--fg)}svg.fdia .fg{fill:var(--soft-fg);font-weight:400}
svg.fdia .br,svg.fdia .ln{fill:none!important;stroke-width:1.6;stroke-linejoin:round;stroke-linecap:round}
svg.fdia .k1{stroke:var(--f1);fill:var(--f1)}svg.fdia .k2{stroke:var(--f2);fill:var(--f2)}svg.fdia .k3{stroke:var(--f3);fill:var(--f3)}
svg.fdia tspan.fk1{fill:var(--f1)}svg.fdia tspan.fk2{fill:var(--f2)}svg.fdia tspan.fk3{fill:var(--f3)}svg.fdia tspan.off{fill:var(--soft-fg);font-weight:400}
svg.fdia .br.off,svg.fdia .ln.off{stroke:var(--line);stroke-dasharray:3 3}svg.fdia circle.off{fill:var(--line);stroke:none}svg.fdia circle{stroke:none}
svg.fdia .lb{font:400 12px 'IBM Plex Mono',ui-monospace,monospace;fill:var(--mut)}svg.fdia .lb.off{fill:var(--soft-fg)}
svg .ax{font-size:11px;fill:var(--soft-fg)}svg .axt{font-size:11px;fill:var(--soft-fg);letter-spacing:.06em}
svg .grid{stroke:var(--line);stroke-width:1}svg .band{fill:var(--soft)}
svg .dot.ok{fill:var(--okdot)}svg .dot.bad{fill:var(--warn)}svg .dot.zero{fill:var(--surface);stroke:var(--soft-fg);stroke-width:1.4}
svg .vl{font-size:11px;fill:var(--mut);font-weight:500}svg .vl.bad{fill:var(--warn)}
svg .gb{stroke-width:1.4}svg .gb.a{fill:color-mix(in srgb,var(--f4) 16%,var(--surface));stroke:var(--f4)}svg .gb.b{fill:color-mix(in srgb,var(--acc) 18%,var(--surface));stroke:var(--acc)}svg .gb.no{fill:none;stroke:var(--line);stroke-dasharray:4 3}
svg .gt{font-size:11px;font-weight:500;fill:var(--fg)}svg .gt.no{fill:var(--soft-fg);font-weight:400}svg .gc{font-size:11px;fill:var(--mut)}svg .gc.bad{fill:var(--warn);font-weight:500}
svg .sep{stroke:var(--soft-fg);stroke-dasharray:2 3}svg .fw{stroke:var(--fg);stroke-width:2}
svg .rb.r-gene{fill:var(--soft-fg)}svg .rb.r-3{fill:var(--f1)}svg .rb.r-5{fill:var(--f2)}svg .rb.r-7{fill:var(--f3)}
.keys{display:flex;flex-wrap:wrap;gap:6px 18px;font-size:11px;color:var(--soft-fg);margin:6px 0 4px}.keys i{display:inline-block;width:12px;height:12px;border-radius:3px;vertical-align:-2px;margin-right:6px;border:1.4px solid;-webkit-print-color-adjust:exact;print-color-adjust:exact}
.keys i.a{background:color-mix(in srgb,var(--f4) 16%,var(--surface));border-color:var(--f4)}.keys i.b{background:color-mix(in srgb,var(--acc) 18%,var(--surface));border-color:var(--acc)}.keys i.no{border-color:var(--line);border-style:dashed}.keys i.fw{border:0;border-top:2px solid var(--fg);border-radius:0;height:6px}
.keys i.ok{background:var(--okdot);border-color:var(--okdot);border-radius:50%}.keys i.bad{background:var(--warn);border-color:var(--warn);border-radius:50%}.keys i.band{background:var(--soft);border-color:var(--line)}
.prose{padding:8px 20px}.prose p,.prose li{margin:10px 0;color:var(--mut);font-size:13px;line-height:1.65}.prose ul{padding-left:18px}
.tip{cursor:help;text-decoration:underline dotted color-mix(in srgb,var(--soft-fg) 70%,transparent);text-underline-offset:3px;text-decoration-thickness:1px;outline:none}.tip:focus-visible{outline:2px solid var(--acc);outline-offset:2px;border-radius:3px}
#tt{position:fixed;z-index:50;max-width:min(420px,calc(100vw - 24px));background:var(--fg);color:var(--bg);font:400 11.5px/1.55 'IBM Plex Mono',ui-monospace,monospace;letter-spacing:0;text-transform:none;white-space:pre-line;padding:10px 12px;border-radius:10px;box-shadow:0 8px 28px rgba(20,20,19,.22);pointer-events:none;opacity:0;transform:translateY(2px);transition:opacity 120ms var(--ease),transform 120ms var(--ease)}#tt.on{opacity:1;transform:none}
footer{margin-top:48px;border-top:1px solid var(--line);padding-top:18px;color:var(--soft-fg);font-size:12px}
footer p{margin:6px 0}
@page{size:A4;margin:16mm 14mm 18mm;@bottom-right{content:counter(page) ' / ' counter(pages);font:400 9px 'IBM Plex Mono',monospace;color:#6E6C63}@bottom-left{content:'apoe-wgs · RUO';font:400 9px 'IBM Plex Mono',monospace;color:#6E6C63}}
@media print{.bar,nav.tabs{display:none}section.tab-r,section.tab-d{display:block!important}section.tab-d{break-before:page}summary:after{display:none}#tt{display:none}.tip{text-decoration:none}:root{--bg:#fff;--surface:#fff;--fg:#141413;--mut:#3F3E38;--soft-fg:#6E6C63;--line:#D8D5C7;--hair:rgba(216,213,199,.78);--acc-t:#7A5A16;--ok:#248A3D;--okdot:#34C759;--warn:#8a6e00;--soft:#F2F0E8;--f1:#C2410C;--f2:#9A7400;--f3:#4D7C0F;--f4:#0E7490;--shadow:none}main{padding:0;max-width:none}a{color:inherit}tr,summary,.kv,svg{break-inside:avoid}h2,h4{break-after:avoid}body{font-size:11px}.card,.panel,details,.legend{box-shadow:none}.head{grid-template-columns:repeat(4,1fr)}}
@media (max-width:720px){.cards{grid-template-columns:repeat(2,1fr)}h1{font-size:24px}.panel,details{padding-left:14px;padding-right:14px}#tt{max-width:calc(100vw - 16px)}.head{grid-template-columns:repeat(2,1fr)}}
"#;

const JS: &str = r#"
// the switches work without JavaScript (radio fields and CSS); the script only remembers the language
const L=document.getElementById('L-de'),E=document.getElementById('L-en');
try{const s=localStorage.getItem('apoe-wgs-lang');if(s==='de')L.checked=true;if(s==='en')E.checked=true}catch(e){}
function lang(){const l=L.checked?'de':'en';document.documentElement.lang=l;try{localStorage.setItem('apoe-wgs-lang',l)}catch(e){}}
[L,E].forEach(x=>x.addEventListener('change',lang));lang();
document.querySelectorAll('#T-r,#T-d').forEach(x=>x.addEventListener('change',()=>scrollTo(0,0)));
const tt=document.createElement('div');tt.id='tt';tt.setAttribute('role','tooltip');document.body.appendChild(tt);let cur=null;
function showT(el){cur=el;tt.textContent=el.dataset.tip;tt.classList.add('on');const r=el.getBoundingClientRect(),w=tt.offsetWidth,h=tt.offsetHeight;let x=Math.min(Math.max(8,r.left),innerWidth-w-8),y=r.bottom+8;if(y+h>innerHeight-8)y=Math.max(8,r.top-h-8);tt.style.left=x+'px';tt.style.top=y+'px'}
function hideT(){cur=null;tt.classList.remove('on')}
document.addEventListener('pointerover',e=>{if(e.pointerType!=='mouse')return;const el=e.target.closest('[data-tip]');if(el&&el!==cur)showT(el);else if(!el&&cur)hideT()});
document.addEventListener('focusin',e=>{const el=e.target.closest('[data-tip]');if(el)showT(el)});document.addEventListener('focusout',hideT);
document.addEventListener('click',e=>{const el=e.target.closest('[data-tip]');if(el&&el.tagName!=='A')showT(el);else if(!el)hideT()});
addEventListener('scroll',hideT,{passive:true});addEventListener('keydown',e=>{if(e.key==='Escape')hideT()});
addEventListener('beforeprint',()=>document.querySelectorAll('details').forEach(d=>d.open=true));
"#;

fn val(v: &Value) -> String {
    match v {
        Value::Null => "-".into(),
        Value::String(s) => s.clone(),
        Value::Bool(b) => if *b { "✓".into() } else { "✗".into() },
        x => x.to_string(),
    }
}

/// a label with an explanation shown on hover, focus or tap
fn tip(text: &str, explain: &str) -> String {
    format!("<span class=\"tip\" tabindex=\"0\" data-tip=\"{}\">{text}</span>", esc(explain))
}


fn num(v: &Value) -> f64 {
    v.as_f64().unwrap_or(0.0)
}

/// round axis values from 0 up to at most top: steps of 1, 2 or 5 times a power of ten
fn ticks(top: f64) -> Vec<f64> {
    let raw = (top / 4.0).max(1e-9);
    let p = 10f64.powf(raw.log10().floor());
    let step = [1.0, 2.0, 5.0, 10.0].iter().map(|m| m * p).find(|s| *s >= raw).unwrap();
    (0..).map(|i| i as f64 * step).take_while(|v| *v <= top).collect()
}

/// the smallest round axis end (1, 2 or 5 times a power of ten, or a multiple of the step) at or above v
fn axis_top(v: f64) -> f64 {
    let v = v.max(1.0);
    let p = 10f64.powf(v.log10().floor());
    [1.0, 2.0, 2.5, 5.0, 10.0].iter().map(|m| m * p).find(|s| *s >= v).unwrap()
}

/// gene map of the window (APOE with its four exons, the two sites) over the read depth along the
/// window in bins of 50 bases
fn fig_map(det: &Value, de: bool) -> String {
    let t = |d: &'static str, e: &'static str| if de { d } else { e };
    let w = &det["window"];
    let (w0, w1) = (num(&w["start"]), num(&w["end"]) + 1.0);
    let (l, wd) = (64.0, 800.0);
    let x = |p: f64| l + (p - w0) / (w1 - w0) * wd;
    let depth: Vec<f64> = w["depth"].as_array().map(|a| a.iter().map(num).collect()).unwrap_or_default();
    let bin = num(&w["bin"]);
    let top = axis_top(depth.iter().cloned().fold(0.0, f64::max));
    let (y0, h) = (232.0, 120.0);
    let y = |v: f64| y0 - v / top * h;
    let mut o = String::from("<svg viewBox=\"0 0 900 290\" role=\"img\">");
    // gene: line over the gene, boxes for the exons, arrow for the direction (plus strand)
    let g = w["gene"].as_array().cloned().unwrap_or_default();
    let (g0, g1) = (num(&g[0]), num(&g[1]) + 1.0);
    o.push_str(&format!("<line class=\"fw\" x1=\"{:.1}\" y1=\"44\" x2=\"{:.1}\" y2=\"44\"/>", x(g0), x(g1)));
    o.push_str(&format!("<text class=\"gt\" x=\"{:.1}\" y=\"24\">APOE (+)</text>", x(g0)));
    for (i, e) in w["exons"].as_array().cloned().unwrap_or_default().iter().enumerate() {
        let (a, b) = (num(&e[0]), num(&e[1]) + 1.0);
        o.push_str(&format!("<rect class=\"gb b\" x=\"{:.1}\" y=\"34\" width=\"{:.1}\" height=\"20\" rx=\"2\"/><text class=\"gc\" x=\"{:.1}\" y=\"72\" text-anchor=\"middle\">{}{}</text>", x(a), (x(b) - x(a)).max(2.0), (x(a) + x(b)) / 2.0, t("Exon ", "exon "), i + 1));
    }
    // the two sites: marks on exon 4 and their labels
    for (i, s) in w["sites"].as_array().cloned().unwrap_or_default().iter().enumerate() {
        let px = x(num(&s["pos"]) + 0.5);
        let ly = 92.0 + 14.0 * i as f64;
        o.push_str(&format!("<line class=\"pk\" x1=\"{px:.1}\" y1=\"30\" x2=\"{px:.1}\" y2=\"{:.1}\"/><text class=\"vl\" x=\"{:.1}\" y=\"{ly:.1}\" text-anchor=\"end\">{}</text>", ly - 10.0, px - 4.0, esc(s["id"].as_str().unwrap_or(""))));
    }
    // depth
    for v in ticks(top) {
        o.push_str(&format!("<line class=\"grid\" x1=\"{l}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\"/><text class=\"ax\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\">{v}</text>", y(v), l + wd, y(v), l - 6.0, y(v) + 4.0));
    }
    let mut path = format!("M{:.1},{:.1}", x(w0), y(0.0));
    for (i, d) in depth.iter().enumerate() {
        let a = w0 + i as f64 * bin;
        path.push_str(&format!(" L{:.1},{:.1} L{:.1},{:.1}", x(a), y(*d), x((a + bin).min(w1)), y(*d)));
    }
    path.push_str(&format!(" L{:.1},{:.1} Z", x(w1), y(0.0)));
    o.push_str(&format!("<path class=\"dp\" d=\"{path}\"/>"));
    o.push_str(&format!("<line class=\"axl\" x1=\"{l}\" y1=\"{y0}\" x2=\"{:.1}\" y2=\"{y0}\"/><line class=\"axl\" x1=\"{l}\" y1=\"{y0}\" x2=\"{l}\" y2=\"{:.1}\"/>", l + wd, y0 - h));
    for k in 0..=7 {
        let p = w0 - 1.0 + k as f64 * 1000.0;
        if p < w0 - 1.0 || p > w1 {
            continue;
        }
        o.push_str(&format!("<line class=\"axl\" x1=\"{0:.1}\" y1=\"{y0}\" x2=\"{0:.1}\" y2=\"{1}\"/><text class=\"ax\" x=\"{0:.1}\" y=\"{2}\" text-anchor=\"middle\">{3:.3}</text>", x(p.max(w0)), y0 + 4.0, y0 + 17.0, p / 1e6));
    }
    o.push_str(&format!(
        "<text class=\"axt\" x=\"{:.1}\" y=\"284\" text-anchor=\"middle\">{}</text><text class=\"axt\" transform=\"translate(14,{:.1}) rotate(-90)\" text-anchor=\"middle\">{}</text></svg>",
        l + wd / 2.0,
        t("Position auf chr19, GRCh38 (Mb)", "position on chr19, GRCh38 (Mb)"),
        y0 - h / 2.0,
        t("Reads je Base", "reads per base")
    ));
    o
}

/// reads per allele at both sites: stacked bars (reference, alternative, other base) on one axis
fn fig_reads(rep: &Value, de: bool) -> String {
    let t = |d: &'static str, e: &'static str| if de { d } else { e };
    let empty = vec![];
    let sites = rep["sites"].as_array().unwrap_or(&empty);
    let top = axis_top(sites.iter().map(|s| num(&s["depth"])).fold(5.0, f64::max));
    let (l, wd) = (150.0, 640.0);
    let x = |v: f64| l + v / top * wd;
    let mut o = format!("<svg viewBox=\"0 0 900 {}\" role=\"img\">", 60 + 44 * sites.len());
    let yb = 16.0 + 44.0 * sites.len() as f64;
    for v in ticks(top) {
        o.push_str(&format!("<line class=\"grid\" x1=\"{0:.1}\" y1=\"10\" x2=\"{0:.1}\" y2=\"{yb}\"/><text class=\"ax\" x=\"{0:.1}\" y=\"{1}\" text-anchor=\"middle\">{v}</text>", x(v), yb + 14.0));
    }
    for (i, s) in sites.iter().enumerate() {
        let yy = 18.0 + 44.0 * i as f64;
        let (r, a, oth) = (num(&s["ref_count"]), num(&s["alt_count"]), num(&s["other_count"]));
        let gt = s["genotype"].as_str().unwrap_or("");
        let shown = if gt == "uncertain" { format!("{} ?", s["best"].as_str().unwrap_or("")) } else { gt.to_string() };
        o.push_str(&format!("<text class=\"gt\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\">{}</text><text class=\"gc\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\">{}</text>", l - 10.0, yy + 11.0, esc(s["id"].as_str().unwrap_or("")), l - 10.0, yy + 25.0, esc(&shown)));
        let mut at = 0.0;
        for (v, cls, b) in [(r, "vr", s["ref_base"].as_str().unwrap_or("")), (a, "va", s["alt_base"].as_str().unwrap_or("")), (oth, "vo", "")] {
            if v > 0.0 {
                o.push_str(&format!("<rect class=\"{cls}\" x=\"{:.1}\" y=\"{yy}\" width=\"{:.1}\" height=\"28\" rx=\"2\"/>", x(at), x(at + v) - x(at)));
                if x(at + v) - x(at) > 34.0 && !b.is_empty() {
                    o.push_str(&format!("<text class=\"bl\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{b} {v}</text>", (x(at) + x(at + v)) / 2.0, yy + 18.0));
                }
            }
            at += v;
        }
    }
    o.push_str(&format!("<line class=\"axl\" x1=\"{l}\" y1=\"{yb}\" x2=\"{:.1}\" y2=\"{yb}\"/><text class=\"axt\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{}</text></svg>", l + wd, l + wd / 2.0, yb + 36.0, t("Reads (Fragmente) mit verwertbarer Base", "reads (fragments) with a usable base")));
    o
}

/// fragments that read both sites, by haplotype: one bar per haplotype (rs429358-rs7412)
fn fig_phase(rep: &Value, de: bool) -> String {
    let t = |d: &'static str, e: &'static str| if de { d } else { e };
    let ph = &rep["phase"];
    let rows = [("T-T", "ε2", num(&ph["tt"])), ("T-C", "ε3", num(&ph["tc"])), ("C-C", "ε4", num(&ph["cc"])), ("C-T", "ε1", num(&ph["ct"]))];
    let top = axis_top(rows.iter().map(|r| r.2).fold(5.0, f64::max));
    let (l, wd) = (150.0, 640.0);
    let x = |v: f64| l + v / top * wd;
    let yb = 12.0 + 30.0 * rows.len() as f64;
    let mut o = format!("<svg viewBox=\"0 0 900 {}\" role=\"img\">", yb + 44.0);
    for v in ticks(top) {
        o.push_str(&format!("<line class=\"grid\" x1=\"{0:.1}\" y1=\"8\" x2=\"{0:.1}\" y2=\"{yb}\"/><text class=\"ax\" x=\"{0:.1}\" y=\"{1}\" text-anchor=\"middle\">{v}</text>", x(v), yb + 14.0));
    }
    for (i, (h, a, n)) in rows.iter().enumerate() {
        let yy = 12.0 + 30.0 * i as f64;
        o.push_str(&format!("<text class=\"gt\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\">{h} · {a}</text>", l - 10.0, yy + 15.0));
        if *n > 0.0 {
            o.push_str(&format!("<rect class=\"va\" x=\"{l}\" y=\"{yy}\" width=\"{:.1}\" height=\"20\" rx=\"2\"/>", x(*n) - l));
        }
        o.push_str(&format!("<text class=\"vl\" x=\"{:.1}\" y=\"{:.1}\">{n}</text>", x(*n) + 6.0, yy + 15.0));
    }
    o.push_str(&format!("<line class=\"axl\" x1=\"{l}\" y1=\"{yb}\" x2=\"{:.1}\" y2=\"{yb}\"/><line class=\"axl\" x1=\"{l}\" y1=\"8\" x2=\"{l}\" y2=\"{yb}\"/><text class=\"axt\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{}</text></svg>", l + wd, l + wd / 2.0, yb + 36.0, t("Fragmente über beiden Stellen", "fragments over both sites")));
    o
}

/// base qualities of the reads at one site, by allele: dots at (quality, count)
/// quartiles by linear interpolation and whiskers after Tukey: [low whisker, q1, median, q3, high whisker]
fn tukey(v: &[f64]) -> [f64; 5] {
    let q = |p: f64| {
        let r = p * (v.len() - 1) as f64;
        let (i, f) = (r.floor() as usize, r - r.floor());
        if i + 1 < v.len() { v[i] + f * (v[i + 1] - v[i]) } else { v[i] }
    };
    let (q1, md, q3) = (q(0.25), q(0.5), q(0.75));
    let iqr = q3 - q1;
    let lo = v.iter().cloned().find(|x| *x >= q1 - 1.5 * iqr).unwrap();
    let hi = v.iter().rev().cloned().find(|x| *x <= q3 + 1.5 * iqr).unwrap();
    [lo, q1, md, q3, hi]
}

fn fig_quals(q: &Value, rep_site: &Value, de: bool) -> String {
    let t = |d: &'static str, e: &'static str| if de { d } else { e };
    let rows: Vec<Vec<f64>> = q["by_quality"].as_array().map(|a| a.iter().map(|r| r.as_array().map(|x| x.iter().map(num).collect()).unwrap_or_default()).collect()).unwrap_or_default();
    let qmax = 45.0;
    let top = axis_top(rows.iter().map(|r| r[1].max(r[2]).max(r[3])).fold(5.0, f64::max));
    let (l, wd, y0, h) = (64.0, 800.0, 170.0, 140.0);
    let x = |v: f64| l + v.min(qmax) / qmax * wd;
    let y = |v: f64| y0 - v / top * h;
    // box plots after Tukey per allele below the axis, same x scale (one box per allele with reads)
    let alleles: Vec<(usize, &str, &str)> = [(1usize, "vr", "--f4"), (2, "va", "--acc")].into_iter().filter(|(k, _, _)| rows.iter().any(|r| r[*k] > 0.0)).map(|(k, c, v)| (k, c, v)).collect();
    let hh = 226.0 + 26.0 * alleles.len() as f64;
    let mut o = format!("<svg viewBox=\"0 0 900 {hh:.0}\" role=\"img\">");
    for (i, (k, cls, var)) in alleles.iter().enumerate() {
        let mut v: Vec<f64> = rows.iter().flat_map(|r| std::iter::repeat(r[0]).take(r[*k] as usize)).collect();
        v.sort_by(|a, b| a.total_cmp(b));
        let [lo, q1, md, q3, hi] = tukey(&v);
        let cy = 236.0 + 26.0 * i as f64;
        let st = format!("stroke:var({var});stroke-width:1.6");
        o.push_str(&format!("<text class=\"ax\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\">n = {}</text>", l - 6.0, cy + 4.0, v.len()));
        o.push_str(&format!("<line style=\"{st}\" x1=\"{:.1}\" y1=\"{cy}\" x2=\"{:.1}\" y2=\"{cy}\"/><line style=\"{st}\" x1=\"{:.1}\" y1=\"{cy}\" x2=\"{:.1}\" y2=\"{cy}\"/>", x(lo), x(q1), x(q3), x(hi)));
        o.push_str(&format!("<line style=\"{st}\" x1=\"{0:.1}\" y1=\"{1}\" x2=\"{0:.1}\" y2=\"{2}\"/><line style=\"{st}\" x1=\"{3:.1}\" y1=\"{1}\" x2=\"{3:.1}\" y2=\"{2}\"/>", x(lo), cy - 5.0, cy + 5.0, x(hi)));
        o.push_str(&format!("<rect class=\"{cls}\" style=\"{st};fill-opacity:.35\" x=\"{:.1}\" y=\"{:.1}\" width=\"{:.1}\" height=\"14\"/>", x(q1), cy - 7.0, (x(q3) - x(q1)).max(2.0)));
        o.push_str(&format!("<line class=\"fw\" x1=\"{0:.1}\" y1=\"{1}\" x2=\"{0:.1}\" y2=\"{2}\"/>", x(md), cy - 7.0, cy + 7.0));
        for p in v.iter().filter(|p| **p < lo || **p > hi) {
            o.push_str(&format!("<circle class=\"{cls}\" cx=\"{:.1}\" cy=\"{cy}\" r=\"2.4\"/>", x(*p)));
        }
    }
    for v in ticks(top) {
        o.push_str(&format!("<line class=\"grid\" x1=\"{l}\" y1=\"{0:.1}\" x2=\"{1:.1}\" y2=\"{0:.1}\"/><text class=\"ax\" x=\"{2:.1}\" y=\"{3:.1}\" text-anchor=\"end\">{v}</text>", y(v), l + wd, l - 6.0, y(v) + 4.0));
    }
    for v in [0.0, 10.0, 20.0, 30.0, 40.0] {
        o.push_str(&format!("<line class=\"axl\" x1=\"{0:.1}\" y1=\"{y0}\" x2=\"{0:.1}\" y2=\"{1}\"/><text class=\"ax\" x=\"{0:.1}\" y=\"{2}\" text-anchor=\"middle\">{v}</text>", x(v), y0 + 4.0, y0 + 17.0));
    }
    let bq = crate::call::min_bq() as f64;
    o.push_str(&format!("<line class=\"sep\" x1=\"{0:.1}\" y1=\"{1:.1}\" x2=\"{0:.1}\" y2=\"{y0}\"/>", x(bq - 0.5), y0 - h));
    for r in &rows {
        for (k, cls) in [(1, "vr"), (2, "va"), (3, "vo")] {
            if r[k] > 0.0 {
                let dx = (k as f64 - 2.0) * 4.0;
                o.push_str(&format!("<circle class=\"{cls}\" cx=\"{:.1}\" cy=\"{:.1}\" r=\"3.2\"/>", x(r[0]) + dx, y(r[k])));
            }
        }
    }
    o.push_str(&format!(
        "<line class=\"axl\" x1=\"{l}\" y1=\"{y0}\" x2=\"{:.1}\" y2=\"{y0}\"/><line class=\"axl\" x1=\"{l}\" y1=\"{y0}\" x2=\"{l}\" y2=\"{:.1}\"/><text class=\"axt\" x=\"{:.1}\" y=\"212\" text-anchor=\"middle\">{} · {}</text><text class=\"axt\" transform=\"translate(14,{:.1}) rotate(-90)\" text-anchor=\"middle\">{}</text></svg>",
        l + wd,
        y0 - h,
        l + wd / 2.0,
        esc(rep_site["id"].as_str().unwrap_or("")),
        t("Basenqualität (Phred)", "base quality (Phred)"),
        y0 - h / 2.0,
        t("Reads", "reads")
    ));
    o
}

/// the head cell "Input": file names, the assembly of a BAM/CRAM and the reference (built in unless
/// a FASTA was given), from the run log; a result without run log shows only "-".
fn input_line(inputs: &[Value], log: &[Value], de: bool) -> String {
    let t = |d: &'static str, e: &'static str| if de { d } else { e };
    let Some(hd) = log.iter().find(|e| e["kind"] == "header") else { return "-".into() };
    let name = |x: &Value| esc(x["name"].as_str().unwrap_or("-"));
    let aligned = hd["mode"] == "bam/cram";
    let files: Vec<String> = inputs.iter().take(if aligned { 1 } else { inputs.len() }).map(name).collect();
    let mut parts = vec![if files.is_empty() { "-".to_string() } else { files.join(", ") }];
    if aligned {
        if let Some(b) = log.iter().find(|e| e["kind"] == "decision" && e["subject"] == "reference").and_then(|e| e["values"]["build"].as_str()) {
            parts.push(esc(b));
        }
    }
    let reference = match inputs.get(1).filter(|_| aligned) {
        Some(fa) => name(fa),
        None => t("eingebaut", "built&nbsp;in").into(),
    };
    parts.push(format!("{} {reference}", t("Referenz:", "reference:")));
    nw_join(&parts)
}

fn one(rep: &Value, part: &Value, det: &Value, log: &[Value], de: bool) -> String {
    let m = part["messages"][if de { "de" } else { "en" }].as_str().unwrap_or("").to_string();
    let r = |t: &Value| esc(&crate::report::resolve(&m, t));
    let k = |key: &str| r(&json!({"key": key}));
    let t = |d: &'static str, e: &'static str| if de { d } else { e };
    let empty = vec![];
    let list = |v: &Value| v.as_array().unwrap_or(&empty).clone();
    let h = &part["head"];
    let ap = &rep["apoe"];
    let sites = list(&rep["sites"]);
    let ph = &rep["phase"];
    let mut o = String::new();

    let sample = h["sample"].as_str().unwrap_or("");
    o.push_str(&format!("<div class=\"ruo\">{}</div>\n<div class=\"eyebrow\">{}</div><h1>{}</h1>\n", r(&h["notice"]), t("APOE aus dem Genom", "APOE from the genome"), esc(sample)));
    let all_in = list(&h["inputs"]);
    let mut in_tip: Vec<String> = all_in.iter().map(|x| format!("{} · {} bytes · crc32 {} ({})", x["name"].as_str().unwrap_or(""), val(&x["bytes"]), val(&x["crc32"]), val(&x["crc32_scope"]))).collect();
    in_tip.push(t("Referenz: im Programm eingebautes Fenster von GRCh38 um APOE (chr19:44 904 001-44 911 000), in GRCh37 basengleich.", "Reference: window of GRCh38 around APOE built into the program (chr19:44,904,001-44,911,000), base for base the same in GRCh37.").into());
    let input = input_line(&all_in, log, de);
    let crc = h["result"]["crc32"].as_str().unwrap_or("").to_uppercase();
    let qok = part["quality"]["ok"].as_bool();
    let mind = sites.iter().map(|s| num(&s["depth"]) as u64).min().unwrap_or(0);
    let cells = [
        (tip(t("Probe", "Sample"), t("Name der Probe, aus dem Namen der Ausgabedateien.", "Name of the sample, from the name of the output files.")), esc(sample)),
        (tip(t("Berichtsnummer", "Report number"), t("Prüfsumme (CRC32) der Ergebnisdatei: gleiches Ergebnis, gleiche Nummer; jede Änderung gibt eine andere.", "Checksum (CRC32) of the result file: same result, same number; any change gives another.")), format!("APOE-{}", esc(&crc))),
        (tip(t("Eingabe", "Input"), &in_tip.join("\n")), input),
        (tip(t("Laufzeit", "Run time"), t("Dauer des Laufs von der Eingabe bis zum Ergebnis.", "Time of the run from input to result.")), h["runtime_s"].as_f64().map(|s| format!("{s:.1} s")).unwrap_or("-".into())),
        (tip(t("Software", "Software"), &format!("apoe-wgs {} · commit {}", val(&rep["version"]), val(&h["commit"]))), format!("apoe-wgs {}", esc(&val(&rep["version"])))),
        (tip(t("Reads an den Stellen", "Reads at the sites"), t("Kleinere der beiden Zahlen: Fragmente mit verwertbarer Base (Qualität ab 13) an rs429358 und rs7412, ohne Duplikate.", "The smaller of the two numbers: fragments with a usable base (quality 13 or more) at rs429358 and rs7412, without duplicates.")), mind.to_string()),
        (
            tip(t("Qualität", "Quality"), t("Bestanden, wenn alle Prüfungen der Tabelle „Qualität des Laufs“ erfüllt sind; sonst eingeschränkt.", "Passed when all checks of the table “Run quality” are met; otherwise limited.")),
            match qok {
                Some(true) => format!("<span class=\"ok\">{}</span>", t("bestanden", "passed")),
                Some(false) => format!("<span class=\"warn\">{}</span>", t("eingeschränkt", "limited")),
                None => "-".into(),
            },
        ),
    ];
    o.push_str("<div class=\"head\">");
    for (i, (a, b)) in cells.into_iter().enumerate() {
        o.push_str(&format!("<div{}><span>{a}</span><b>{b}</b></div>", if i == 2 { " class=\"w2\"" } else { "" }));
    }
    o.push_str("</div>\n");
    let has_det = det.is_object();
    if has_det {
        o.push_str(&format!("<nav class=\"tabs seg\"><label for=\"T-r\" data-tab=\"r\">{}</label><label for=\"T-d\" data-tab=\"d\">{}</label></nav>\n", t("Ergebnis", "Result"), t("Details", "Details")));
    }
    o.push_str("<section class=\"tab-r\">\n");

    // cards
    let card = |w: bool, big: String, label: String| format!("<div class=\"card{}\"><b>{big}</b><span>{label}</span></div>", if w { " w" } else { "" });
    let called = ap["call"] != "uncertain";
    let best = ap["best"].as_str().unwrap_or("");
    o.push_str("<div class=\"cards\">");
    o.push_str(&card(
        !called,
        if called { eps(best) } else { format!("{} ?", eps(best)) },
        tip(t("APOE-Genotyp", "APOE genotype"), &format!("{} {}", t("Qualität (Phred):", "quality (Phred):"), val(&ap["quality"]))),
    ));
    for s in &sites {
        let gt = s["genotype"].as_str().unwrap_or("");
        o.push_str(&card(
            gt == "uncertain",
            if gt == "uncertain" { format!("{} ?", val(&s["best"])) } else { gt.to_string() },
            tip(&esc(s["id"].as_str().unwrap_or("")), &format!("GQ {} · {} reads ({} {}, {} {})", val(&s["gq"]), val(&s["depth"]), val(&s["ref_count"]), val(&s["ref_base"]), val(&s["alt_count"]), val(&s["alt_base"]))),
        ));
    }
    let span = num(&ph["tt"]) + num(&ph["tc"]) + num(&ph["cc"]) + num(&ph["ct"]);
    o.push_str(&card(
        ph["decided_by"] == "population",
        match ph["decided_by"].as_str() {
            Some("reads") => t("aus Reads", "from reads").into(),
            Some("reads_and_population") => t("Reads + Häufigkeit", "reads + frequency").into(),
            Some(_) => t("Häufigkeit", "frequency").into(),
            None => t("eindeutig", "unambiguous").into(),
        },
        tip(t("Phase", "Phase"), &format!("{} {span}", t("Fragmente über beiden Stellen:", "fragments over both sites:"))),
    ));
    o.push_str("</div>\n");
    for l in list(&part["limits"]).iter().filter(|l| l["sample"] == true) {
        o.push_str(&format!("<div class=\"alert\">{}</div>\n", r(&l["text"])));
    }
    o.push_str(&format!("<h2>{}</h2>\n<div class=\"panel\"><ul class=\"find\">\n", k("sec-findings")));
    for f in list(&part["findings"]) {
        let lv = f["certainty"]["level"].as_str().unwrap_or("none");
        o.push_str(&format!("<li><span class=\"lv {lv}\"></span>{}</li>\n", r(&f["text"])));
    }
    o.push_str("</ul></div>\n");

    o.push_str(&format!(
        "<h2>{}</h2>\n<div class=\"panel fig\">{}<div class=\"keys\"><span><i class=\"vr\"></i>{}</span><span><i class=\"va\"></i>{}</span><span><i class=\"vo\"></i>{}</span></div><p class=\"note\">{}</p></div>\n",
        k("chart-reads"),
        fig_reads(rep, de),
        t("Referenzbase", "reference base"),
        t("Variante", "variant"),
        t("andere Base", "other base"),
        t(
            "Je Stelle die Fragmente mit verwertbarer Base (Qualität ab 13), ohne Duplikate; zwei Mates an derselben Stelle zählen einmal. Etwa halb und halb heißt heterozygot, fast nur eine Base homozygot. rs429358: T = Cys112 (ε2, ε3), C = Arg112 (ε4). rs7412: C = Arg158 (ε3, ε4), T = Cys158 (ε2).",
            "Per site the fragments with a usable base (quality 13 or more), without duplicates; two mates at the same site count once. About half and half means heterozygous, nearly only one base homozygous. rs429358: T = Cys112 (ε2, ε3), C = Arg112 (ε4). rs7412: C = Arg158 (ε3, ε4), T = Cys158 (ε2)."
        )
    ));
    o.push_str(&format!(
        "<h2>{}</h2>\n<div class=\"panel fig\">{}<div class=\"keys\"><span><i class=\"va\"></i>{}</span></div><p class=\"note\">{}</p></div>\n",
        t("Phase: Fragmente über beiden Stellen", "Phase: fragments over both sites"),
        fig_phase(rep, de),
        t("Fragmente je Haplotyp", "fragments per haplotype"),
        t(
            "Ein Fragment (ein Read oder ein Read-Paar), das beide Stellen liest, zeigt, welche Basen auf demselben Chromosom liegen. Bei ε2/ε4 tragen die Fragmente T-T und C-C, bei ε1/ε3 C-T und T-C. Wichtig ist das nur, wenn beide Stellen heterozygot sind.",
            "A fragment (one read or one read pair) that reads both sites shows which bases lie on the same chromosome. With ε2/ε4 the fragments carry T-T and C-C, with ε1/ε3 C-T and T-C. This matters only when both sites are heterozygous."
        )
    ));
    if has_det {
        o.push_str(&format!(
            "<h2>{}</h2>\n<div class=\"panel fig\">{}<div class=\"keys\"><span><i class=\"b\"></i>{}</span><span><i class=\"fw\"></i>{}</span><span><i class=\"pkk\"></i>{}</span><span><i class=\"dpk\"></i>{}</span></div><p class=\"note\">{}</p></div>\n",
            t("APOE-Gen und Lesetiefe", "APOE gene and read depth"),
            fig_map(det, de),
            t("Exon", "exon"),
            t("Gen (Introns)", "gene (introns)"),
            t("rs429358, rs7412", "rs429358, rs7412"),
            t("Reads je Base, Mittel je 50 Basen", "reads per base, mean per 50 bases"),
            t(
                "Oben das APOE-Gen im eingebauten Fenster mit seinen vier Exons (Transkript NM_000041.4); beide Stellen liegen in Exon 4. Unten die Zahl der ausgerichteten Reads je Base. Exon 4 ist sehr GC-reich; viele Sequenzierungen decken es schwächer ab als die Umgebung.",
                "Top: the APOE gene in the built-in window with its four exons (transcript NM_000041.4); both sites lie in exon 4. Bottom: the number of aligned reads per base. Exon 4 is very GC-rich; many sequencing runs cover it less than its surroundings."
            )
        ));
    }
    for x in list(&part["results"]).iter().filter(|x| x["kind"] == "table") {
        let head: Vec<String> = list(&x["columns"]).iter().map(&r).collect();
        let rows: Vec<Vec<String>> = list(&x["rows"]).iter().map(|row| list(row).iter().map(|c| if c.is_object() { r(c) } else { esc(&val(c)) }).collect()).collect();
        o.push_str(&format!("<h2>{}</h2>\n{}", r(&x["title"]), grid(&head, &rows)));
    }
    o.push_str(&format!("<h2>{}</h2>\n<div class=\"panel prose\"><ul>", k("sec-meaning")));
    for x in list(&part["meaning"]) {
        o.push_str(&format!("<li>{}</li>", r(&x)));
    }
    o.push_str("</ul></div>\n");
    o.push_str(&format!("<h2>{}</h2>\n<div class=\"panel\"><table>", k("sec-quality")));
    for q in list(&part["quality"]["items"]) {
        let mark = match q["ok"].as_bool() {
            Some(true) => "<span class=\"ok\">✓</span>",
            Some(false) => "<span class=\"warn\">!</span>",
            None => "",
        };
        o.push_str(&format!("<tr><td style=\"width:2em\">{mark}</td><td>{}</td><td class=\"n\">{}</td><td class=\"note\">{}</td></tr>", r(&q["label"]), esc(&val(&q["value"])), r(&q["requirement"])));
    }
    o.push_str("</table></div>\n");
    o.push_str(&format!("<h2>{}</h2>\n<div class=\"panel prose\"><p>{}</p><p>{}</p></div>\n", k("sec-method"), r(&part["method"]["text"]), r(&part["method"]["paper"]["text"])));
    o.push_str(&format!("<h2>{}</h2>\n<div class=\"panel prose\"><ul>", k("sec-validation")));
    for v in list(&part["validation"]) {
        o.push_str(&format!("<li>{}</li>", r(&v["text"])));
    }
    o.push_str(&format!("</ul></div>\n<h2>{}</h2>\n<div class=\"panel prose\"><ul>", k("sec-limits")));
    for l in list(&part["limits"]) {
        o.push_str(&format!("<li>{}</li>", r(&l["text"])));
    }
    o.push_str(&format!("</ul></div>\n<h2>{}</h2>\n<div class=\"panel prose\"><ul>", k("sec-references")));
    for x in list(&part["references"]) {
        let link = x["doi"].as_str().map(|d| format!("https://doi.org/{d}")).unwrap_or_else(|| x["url"].as_str().unwrap_or("").to_string());
        o.push_str(&format!("<li>{}{}</li>", esc(x["apa"].as_str().unwrap_or("")), if link.is_empty() { String::new() } else { format!(" <a href=\"{}\">{}</a>", esc(&link), esc(&link)) }));
    }
    o.push_str("</ul></div>\n</section>\n");
    if has_det {
        o.push_str(&details_tab(rep, det, log, de));
    }
    let cite = if DOI.is_empty() { format!("<a href=\"{REPO}\">{REPO}</a>") } else { format!("DOI <a href=\"https://doi.org/{DOI}\">{DOI}</a>") };
    o.push_str(&format!(
        "<footer><p>apoe-wgs {} · Peter Jungwirth, PJ Labs, ORCID <a href=\"https://orcid.org/{ORCID}\">{ORCID}</a> · {} · {} {} · crc32 {}</p></footer>\n",
        esc(&val(&rep["version"])),
        cite,
        t("Ergebnisdatei", "Result file"),
        esc(&val(&h["result"]["file"])),
        esc(&val(&h["result"]["crc32"]))
    ));
    o
}

/// a table in a panel. A column is set right, head and cells alike, when all its cells are numbers
/// (or a mark or "-"); otherwise left, so that head and values of a column always line up.
fn grid(head: &[String], rows: &[Vec<String>]) -> String {
    let numeric = |c: &str| {
        let c = c.trim();
        matches!(c, "-" | "✓" | "✗" | "") || (c.trim_start_matches('-').starts_with(|ch: char| ch.is_ascii_digit()) && c.chars().all(|ch| ch.is_ascii_digit() || " .,/()-–".contains(ch)))
    };
    let right: Vec<bool> = (0..head.len()).map(|i| i > 0 && rows.iter().any(|r| r.get(i).is_some_and(|c| c.starts_with(|ch: char| ch.is_ascii_digit() || ch == '-'))) && rows.iter().all(|r| r.get(i).is_none_or(|c| numeric(c)))).collect();
    let mut o = String::from("<div class=\"panel\"><table><thead><tr>");
    for (i, h) in head.iter().enumerate() {
        o.push_str(&format!("<th{}>{h}</th>", if right[i] { " class=\"n\"" } else { "" }));
    }
    o.push_str("</tr></thead><tbody>");
    for r in rows {
        o.push_str("<tr>");
        for (i, c) in r.iter().enumerate() {
            o.push_str(&format!("<td class=\"{}\">{c}</td>", if i == 0 { "g" } else if right.get(i) == Some(&true) { "n" } else { "" }));
        }
        o.push_str("</tr>");
    }
    o.push_str("</tbody></table></div>\n");
    o
}

/// the tab "Details": the measurements behind every result, the decisions of the run and its parameters
/// "How the diplotype follows from the two sites": the four haplotypes, and the 3 x 3 matrix of
/// the genotypes of rs429358 (rows) and rs7412 (columns) with the diplotype of each cell, its
/// probability after the reads of this sample (details.json "posterior") and the cell of the
/// result marked.
fn matrix(rep: &Value, det: &Value, de: bool) -> String {
    let t = |d: &'static str, e: &'static str| if de { d } else { e };
    let eps = |s: &str| s.replace('e', "ε");
    let post: Vec<(String, f64)> = det["posterior"].as_array().map(|a| a.as_slice()).unwrap_or(&[]).iter().map(|x| (val(&x["diplotype"]), num(&x["probability"]))).collect();
    let p_of = |d: &str| post.iter().find(|x| x.0 == d).map(|x| x.1);
    let pct = |p: f64| {
        let s = if p >= 0.9995 { "> 99.9 %".to_string() } else if p < 0.0005 { "< 0.1 %".to_string() } else { format!("{:.1} %", 100.0 * p) };
        if de { s.replace('.', ",") } else { s }
    };
    let best = val(&rep["apoe"]["best"]);
    let called = rep["apoe"]["call"] != "uncertain";
    let mut o = format!("<h2>{}</h2>\n<div class=\"panel\"><table class=\"mx\"><thead><tr><th>{}</th><th>ε2</th><th>ε3</th><th>ε4</th><th>ε1 ({})</th></tr></thead><tbody>", t("Wie der Diplotyp entsteht", "How the diplotype follows"), t("Haplotyp (ein Chromosom)", "Haplotype (one chromosome)"), t("selten", "rare"));
    o.push_str(&format!("<tr><td>rs429358 ({})</td><td>T (Cys)</td><td>T (Cys)</td><td>C (Arg)</td><td>C (Arg)</td></tr>", t("Aminosäure 112", "amino acid 112")));
    o.push_str(&format!("<tr><td>rs7412 ({})</td><td>T (Cys)</td><td>C (Arg)</td><td>C (Arg)</td><td>T (Cys)</td></tr></tbody></table>", t("Aminosäure 158", "amino acid 158")));
    // rows: C alleles at rs429358 (0, 1, 2), columns: T alleles at rs7412 (0, 1, 2)
    let cells: [[&[&str]; 3]; 3] = [[&["e3/e3"], &["e2/e3"], &["e2/e2"]], [&["e3/e4"], &["e2/e4", "e1/e3"], &["e1/e2"]], [&["e4/e4"], &["e1/e4"], &["e1/e1"]]];
    o.push_str(&format!("<table class=\"mx mx2\"><thead><tr><th>rs429358 \\ rs7412</th><th>C/C</th><th>C/T</th><th>T/T</th></tr></thead><tbody>"));
    for (i, row) in cells.iter().enumerate() {
        o.push_str(&format!("<tr><td class=\"g\">{}</td>", ["T/T", "T/C", "C/C"][i]));
        for cell in row {
            let hit = cell.contains(&best.as_str());
            let parts: Vec<String> = cell
                .iter()
                .map(|d| {
                    let p = p_of(d).map(|p| format!(" <small>{}</small>", pct(p))).unwrap_or_default();
                    let mark = *d == best;
                    format!("<span class=\"{}\">{}{p}</span>", if mark { "dx on" } else { "dx" }, eps(d))
                })
                .collect();
            o.push_str(&format!("<td class=\"{}\">{}</td>", if hit { if called { "hit" } else { "hit unc" } } else { "" }, parts.join("")));
        }
        o.push_str("</tr>");
    }
    o.push_str("</tbody></table>");
    o.push_str(&format!(
        "<p class=\"note\">{}</p></div>\n",
        t(
            "Zeilen: Genotyp an rs429358, Spalten: Genotyp an rs7412. Jede Zelle nennt den Diplotyp, der aus den beiden Genotypen folgt, und die Wahrscheinlichkeit dieses Diplotyps nach den Reads dieser Probe. Umrandet ist das Ergebnis (gestrichelt: unsicher). Sind beide Stellen heterozygot, gibt es zwei Möglichkeiten: ε2/ε4 (die beiden Varianten liegen auf verschiedenen Chromosomen) oder ε1/ε3 (auf demselben); Fragmente über beide Stellen entscheiden das. Alle Zellen mit ε1 sind sehr selten.",
            "Rows: genotype at rs429358, columns: genotype at rs7412. Each cell names the diplotype that follows from the two genotypes and the probability of this diplotype after the reads of this sample. The result is outlined (dashed: uncertain). When both sites are heterozygous there are two possibilities: ε2/ε4 (the two variants lie on different chromosomes) or ε1/ε3 (on the same one); fragments over both sites decide this. All cells with ε1 are very rare."
        )
    ));
    o
}

fn details_tab(rep: &Value, det: &Value, log: &[Value], de: bool) -> String {
    let t = |d: &'static str, e: &'static str| if de { d } else { e };
    let empty = vec![];
    let list = |v: &Value| v.as_array().unwrap_or(&empty).clone();
    let mut o = String::from("<section class=\"tab-d\">\n");
    let table = |o: &mut String, head: &[&str], rows: Vec<Vec<String>>| {
        let head: Vec<String> = head.iter().map(|h| h.to_string()).collect();
        o.push_str(&grid(&head, &rows));
    };
    o.push_str(&matrix(rep, det, de));
    o.push_str(&format!("<h2>{}</h2>\n", t("Messwerte je Stelle", "Measurements per site")));
    let sites = list(&rep["sites"]);
    table(
        &mut o,
        &[t("Stelle", "Site"), t("Reads", "Reads"), t("Ref./Var./andere", "ref./var./other"), "PL", "GQ", t("mittlere Basenqualität", "mean base quality"), t("Mates uneinig", "mates disagree"), t("Basen unter Q13 oder Lücke", "bases below Q13 or gap")],
        sites
            .iter()
            .map(|s| {
                vec![
                    esc(&val(&s["id"])),
                    val(&s["depth"]),
                    format!("{} / {} / {}", val(&s["ref_count"]), val(&s["alt_count"]), val(&s["other_count"])),
                    list(&s["pl"]).iter().map(val).collect::<Vec<_>>().join(", "),
                    val(&s["gq"]),
                    val(&s["mean_qual"]),
                    val(&s["mate_conflicts"]),
                    val(&s["low_quality"]),
                ]
            })
            .collect(),
    );
    o.push_str(&format!(
        "<p class=\"note\">{}</p>\n",
        t(
            "PL: Phred-skalierte Wahrscheinlichkeiten der Genotypen Referenz/Referenz, Referenz/Variante, Variante/Variante (der wahrscheinlichste = 0). GQ: Qualität des Genotyps aus allen Reads beider Stellen und den Haplotyp-Häufigkeiten (Phred der Wahrscheinlichkeit, dass er falsch ist), höchstens 99; unter der nötigen Qualität (Vorgabe 30, APOE_MIN_GQ) gilt er als unsicher.",
            "PL: Phred-scaled likelihoods of the genotypes reference/reference, reference/variant, variant/variant (the most likely = 0). GQ: quality of the genotype from all reads of both sites and the haplotype frequencies (Phred of the probability that it is wrong), at most 99; below the quality needed (default 30, APOE_MIN_GQ) it counts as uncertain."
        )
    ));
    for (i, q) in list(&det["qualities"]).iter().enumerate() {
        o.push_str(&format!(
            "<h2>{} {}</h2>\n<div class=\"panel fig\">{}<div class=\"keys\"><span><i class=\"vr\"></i>{}</span><span><i class=\"va\"></i>{}</span><span><i class=\"vo\"></i>{}</span></div><p class=\"note\">{}</p></div>\n",
            t("Basenqualität je Allel:", "Base quality per allele:"),
            esc(&val(&q["id"])),
            fig_quals(q, sites.get(i).unwrap_or(&Value::Null), de),
            t("Referenzbase", "reference base"),
            t("Variante", "variant"),
            t("andere Base", "other base"),
            t(
                "Zahl der Reads je Basenqualität an der Stelle (nur verwendete Basen, ab der gestrichelten Linie bei 13). Darunter je Allel mit Reads ein Boxplot nach Tukey (Box 25 bis 75 %, Strich Median, Antennen bis 1,5 x Boxbreite, Punkte darüber hinaus; n = Reads). Liegen die Qualitäten beider Allele gleich, ist keines durch Lesefehler entstanden.",
                "Number of reads per base quality at the site (used bases only, from the dashed line at 13). Below, a box plot after Tukey for each allele with reads (box 25 to 75 %, bar median, whiskers to 1.5 x the box width, dots beyond; n = reads). When both alleles show the same qualities, neither comes from read errors."
            )
        ));
    }
    o.push_str(&format!("<h2>{}</h2>\n", t("Reads und Fragmente", "Reads and fragments")));
    let rd = &det["reads"];
    let fr = &det["fragments"];
    table(
        &mut o,
        &[t("Größe", "Quantity"), t("Wert", "Value")],
        vec![
            vec![t("Fragmente gelesen (Paare oder einzelne Reads)", "fragments read (pairs or single reads)").into(), val(&rd["fragments"])],
            vec![t("Reads gelesen", "reads read").into(), val(&rd["reads"])],
            vec![t("Reads mit APOE-31-mer", "reads with an APOE 31-mer").into(), val(&rd["anchored"])],
            vec![t("Reads auf das Fenster ausgerichtet (Wert ab 30)", "reads aligned to the window (score 30 or more)").into(), val(&rd["aligned"])],
            vec![t("Reads zu lang (über 1000 Basen)", "reads too long (over 1000 bases)").into(), val(&rd["too_long"])],
            vec![t("Fragmente auf dem Fenster", "fragments on the window").into(), val(&fr["fragments"])],
            vec![t("davon Duplikate (gleiche äußere Enden)", "of them duplicates (same outer ends)").into(), val(&fr["duplicates"])],
            vec![t("verwendet", "used").into(), val(&fr["kept"])],
        ],
    );
    let decisions: Vec<&Value> = log.iter().filter(|e| e["kind"] == "decision").collect();
    if !decisions.is_empty() {
        o.push_str(&format!("<h2>{}</h2>\n<div class=\"panel prose\">", t("Entscheidungen des Programms", "Decisions of the program")));
        if de {
            o.push_str("<p>Aus dem Protokoll PREFIX.log.jsonl, im Wortlaut (Englisch).</p>");
        }
        o.push_str("<ul>");
        for d in decisions {
            o.push_str(&format!("<li><b>{} · {}</b>: {} <span class=\"note\">({})</span></li>", esc(&val(&d["step"])), esc(&val(&d["subject"])), esc(&val(&d["decision"])), esc(&val(&d["reason"]))));
        }
        o.push_str("</ul></div>\n");
    }
    if let Some(hd) = log.iter().find(|e| e["kind"] == "header") {
        o.push_str(&format!("<h2>{}</h2>\n", t("Parameter des Laufs", "Parameters of the run")));
        let mut rows: Vec<Vec<String>> = vec![];
        if let Some(m) = hd["parameters"].as_object() {
            for (k, v) in m {
                rows.push(vec![esc(k), esc(&if v.is_string() { val(v) } else { v.to_string() })]);
            }
        }
        if let Some(m) = hd["environment_set"].as_object() {
            for (k, v) in m {
                rows.push(vec![esc(k), esc(&val(v))]);
            }
        }
        rows.push(vec![t("Befehl", "command").into(), esc(&list(&hd["command"]).iter().map(val).collect::<Vec<_>>().join(" "))]);
        table(&mut o, &[t("Parameter", "Parameter"), t("Wert", "Value")], rows);
    }
    o.push_str("</section>\n");
    o
}

/// the page from the result and its report part; first language from `APOE_WGS_LANG` (de/en) or `LANG`
pub fn render(rep: &Value, part: &Value, det: &Value, log: &[Value]) -> String {
    let lang = std::env::var("APOE_WGS_LANG").or_else(|_| std::env::var("LANG")).unwrap_or_default().to_ascii_lowercase();
    let first = if lang.starts_with("de") { "de" } else { "en" };
    let css = CSS.replace("F400", &b64(FONT400)).replace("F500", &b64(FONT500)) + EXTRA_CSS;
    let sample = esc(part["head"]["sample"].as_str().unwrap_or(""));
    let crc = esc(&part["head"]["result"]["crc32"].as_str().unwrap_or("").to_uppercase());
    let mut o = format!(
        "<!DOCTYPE html>\n<html lang=\"{first}\"><head><meta charset=\"utf-8\"><meta name=\"viewport\" content=\"width=device-width,initial-scale=1\">\n<title>apoe-wgs · {sample}</title>\n<style>{css}\n@page{{@bottom-left{{content:'{sample} · APOE-{crc} · apoe-wgs · RUO'}}}}</style></head><body>\n<input class=\"sw\" type=\"radio\" name=\"lang\" id=\"L-de\" aria-label=\"Deutsch\"{}><input class=\"sw\" type=\"radio\" name=\"lang\" id=\"L-en\" aria-label=\"English\"{}><input class=\"sw\" type=\"radio\" name=\"tab\" id=\"T-r\" aria-label=\"Ergebnis / Result\" checked><input class=\"sw\" type=\"radio\" name=\"tab\" id=\"T-d\" aria-label=\"Details\">\n<header class=\"bar\"><div class=\"bar-in\"><div class=\"brand\">PJ Labs <i>·</i> apoe-wgs</div><nav class=\"seg lang\"><label for=\"L-de\">Deutsch</label><label for=\"L-en\">English</label></nav></div></header>\n",
        if first == "de" { " checked" } else { "" },
        if first == "en" { " checked" } else { "" }
    );
    o.push_str(&format!("<main lang=\"de\" class=\"l-de\">\n{}</main>\n<main lang=\"en\" class=\"l-en\">\n{}</main>\n", one(rep, part, det, log, true), one(rep, part, det, log, false)));
    o.push_str("<script>");
    o.push_str(JS);
    o.push_str("</script></body></html>\n");
    o
}

const EXTRA_CSS: &str = "
svg .vr{fill:var(--f4)}svg .va{fill:var(--acc)}svg .vo{fill:var(--soft-fg)}svg .bl{font-size:11px;font-weight:500;fill:var(--surface)}
svg .dp{fill:color-mix(in srgb,var(--f4) 30%,var(--surface));stroke:var(--f4);stroke-width:1}svg .axl{stroke:var(--soft-fg);stroke-width:1}svg .pk{stroke:var(--acc);stroke-width:2}
.keys i.vr{background:var(--f4);border-color:var(--f4)}.keys i.va{background:var(--acc);border-color:var(--acc)}.keys i.vo{background:var(--soft-fg);border-color:var(--soft-fg)}
.keys i.pkk{border:0;border-left:2px solid var(--acc);border-radius:0;width:6px}.keys i.dpk{background:color-mix(in srgb,var(--f4) 30%,var(--surface));border-color:var(--f4)}
";

/// write PREFIX.html (and PREFIX.report.json, which it is built from) from PREFIX.json
pub fn write(prefix: &str) -> Result<(), String> {
    let (_, rep) = crate::report::load(prefix)?;
    crate::report::write(prefix)?;
    let part: Value = serde_json::from_str(&std::fs::read_to_string(format!("{prefix}.report.json")).map_err(|e| e.to_string())?).map_err(|e| e.to_string())?;
    let det: Value = std::fs::read_to_string(format!("{prefix}.details.json")).ok().and_then(|t| serde_json::from_str(&t).ok()).unwrap_or(Value::Null);
    let log: Vec<Value> = std::fs::read_to_string(format!("{prefix}.log.jsonl")).map(|t| t.lines().filter_map(|l| serde_json::from_str(l).ok()).collect()).unwrap_or_default();
    let out = format!("{prefix}.html");
    std::fs::write(&out, render(&rep, &part, &det, &log)).map_err(|e| format!("{out}: {e}"))
}

/// `apoe-wgs html PREFIX.json`: the page again, e.g. after an update of the program
pub fn run(a: &[String]) {
    let Some(j) = a.first() else { crate::errors::fail("AW-E001", "usage: apoe-wgs html PREFIX.json") };
    let prefix = j.strip_suffix(".json").unwrap_or(j);
    if !std::path::Path::new(&format!("{prefix}.json")).is_file() {
        crate::errors::fail("AW-E021", &format!("{prefix}.json not found"));
    }
    write(prefix).unwrap_or_else(|e| if e.contains(".json") { crate::errors::fail("AW-E021", &e) } else { crate::errors::fail("AW-E020", &e) });
    eprintln!("[html] wrote {prefix}.html");
}

/// the parts of the head cell "Input" (file, assembly, reference): each part is an inline block, so
/// a line breaks between parts first and a part breaks in itself only when it is wider than the cell;
/// the separator goes with the following part (the same in all tools)
fn nw_join(parts: &[String]) -> String {
    parts.iter().enumerate().map(|(i, p)| if i == 0 { p.clone() } else { format!(" <span class=\"nw\">·&nbsp;{p}</span>") }).collect()
}

#[cfg(test)]
mod tests {
    #[test]
    fn input_line_names_file_assembly_and_reference() {
        use serde_json::json;
        let f = |n: &str| json!({"name": n});
        let head = |mode: &str| json!({"kind": "header", "mode": mode});
        let build = |b: &str| json!({"kind": "decision", "subject": "reference", "values": {"build": b}});
        let cram = [f("s.cram")];
        assert_eq!(super::input_line(&cram, &[head("bam/cram"), build("GRCh38")], true), "s.cram <span class=\"nw\">·&nbsp;GRCh38</span> <span class=\"nw\">·&nbsp;Referenz: eingebaut</span>");
        assert_eq!(super::input_line(&cram, &[head("bam/cram"), build("GRCh37")], false), "s.cram <span class=\"nw\">·&nbsp;GRCh37</span> <span class=\"nw\">·&nbsp;reference: built&nbsp;in</span>");
        let fa = [f("s.cram"), f("hs38d1.fa")];
        assert_eq!(super::input_line(&fa, &[head("bam/cram"), build("GRCh38")], true), "s.cram <span class=\"nw\">·&nbsp;GRCh38</span> <span class=\"nw\">·&nbsp;Referenz: hs38d1.fa</span>");
        let fq = [f("r1.fq.gz"), f("r2.fq.gz")];
        assert_eq!(super::input_line(&fq, &[head("fastq pair")], true), "r1.fq.gz, r2.fq.gz <span class=\"nw\">·&nbsp;Referenz: eingebaut</span>");
        assert_eq!(super::input_line(&[], &[], true), "-");
    }

    #[test]
    fn axis_ends_are_round() {
        assert_eq!(super::axis_top(47.0), 50.0);
        assert_eq!(super::axis_top(91.0), 100.0);
        assert_eq!(super::axis_top(3.0), 5.0);
        assert_eq!(super::ticks(50.0), vec![0.0, 20.0, 40.0]);
    }
}
