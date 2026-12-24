// NameCheck engine: names, reads, compares and draws open-chain compounds made of
// single-bonded C with F, Cl, Br, I and OH. No libraries, no network, no AI model.
const NC = (() => {
const STEM = ['', 'meth', 'eth', 'prop', 'but', 'pent', 'hex', 'hept', 'oct', 'non', 'dec', 'undec', 'dodec'];
const MULT = ['', '', 'di', 'tri', 'tetra', 'penta', 'hexa', 'hepta', 'octa'];
const BIS = ['', '', 'bis', 'tris', 'tetrakis'];
const HALO = { F: 'fluoro', Cl: 'chloro', Br: 'bromo', I: 'iodo' };
const VAL = { C: 4, O: 2, F: 1, Cl: 1, Br: 1, I: 1 };

/* ---------- molecules: {el:[symbols], adj:[[neighbours]]}, always a tree ---------- */
const mol = () => ({ el: [], adj: [] });
const atom = (m, el, to) => {
  const i = m.el.push(el) - 1; m.adj.push([]);
  if (to !== undefined) { m.adj[i].push(to); m.adj[to].push(i); }
  return i;
};
const isC = (m, i) => m.el[i] === 'C';
const code = (m, i, from) => m.el[i] + '(' + m.adj[i].filter(j => j !== from).map(j => code(m, j, i)).sort().join('') + ')';
const memo = f => { const w = new WeakMap(); return m => w.get(m) || (w.set(m, f(m)), w.get(m)); };
const canon = memo(m => m.el.map((_, i) => code(m, i, -1)).sort()[0]); // same string = same molecule; m must be finished
const count = m => m.el.reduce((o, e) => (o[e] = (o[e] || 0) + 1, o), {});
const smiles = (m, i = 0, from = -1) => {
  const k = m.adj[i].filter(j => j !== from).map(j => smiles(m, j, i));
  return m.el[i] + k.slice(0, -1).map(x => `(${x})`).join('') + (k.at(-1) || '');
};

/* ---------- naming ---------- */
const cmp = (a, b) => {                                                 // compares nested number lists
  if (!Array.isArray(a)) return a - b;
  for (let i = 0; i < Math.max(a.length, b.length); i++) {
    if (a[i] === undefined) return -1; if (b[i] === undefined) return 1;
    const c = cmp(a[i], b[i]); if (c) return c;
  }
  return 0;
};
const letters = s => s.replace(/[^a-z]/g, '');
const alpha = (a, b) => { const x = letters(a), y = letters(b); return x < y ? -1 : x > y ? 1 : a < b ? -1 : a > b ? 1 : 0; };
const paths = (m, start, from) => {                                     // carbon paths going out from start
  const out = [[start]];
  for (const j of m.adj[start]) if (j !== from && isC(m, j)) for (const p of paths(m, j, start)) out.push([start, ...p]);
  return out;
};
const groups = subs => {
  const g = new Map(); for (const s of subs) g.set(s.name, [...(g.get(s.name) || []), s.loc]);
  return [...g].map(([name, locs]) => ({ name, locs: locs.sort((a, b) => a - b) })).sort((a, b) => alpha(a.name, b.name));
};
const prefix = (gs, noLocs) => gs.map(({ name, locs }) => {
  const cx = !(name in SIMPLE);         // substituted substituent: brackets, bis/tris
  const body = (cx ? BIS : MULT)[locs.length] + (cx ? `(${name})` : name);
  return noLocs ? body : locs.join(',') + '-' + body;
}).join(noLocs ? '' : '-');
const subsOn = (m, path, skip) => {
  const on = new Set(path), out = [];
  path.forEach((a, i) => m.adj[a].forEach(j => {
    if (on.has(j) || j === skip) return;
    if (isC(m, j)) out.push({ loc: i + 1, name: yl(m, j, a), atom: j });
    else out.push({ loc: i + 1, name: m.el[j] === 'O' ? 'hydroxy' : HALO[m.el[j]], atom: j });
  }));
  return out;
};
const yl = (m, root, from) => {                                         // name of a branch, attached at root
  const arms = paths(m, root, from), all = [];
  for (const p of arms) for (const q of arms) if (p.length === 1 || q.length === 1 || p[1] !== q[1]) all.push([...p.slice(1).reverse(), ...q]);
  let best;
  for (const p of all) {
    const at = p.indexOf(root) + 1, subs = subsOn(m, p, from), g = groups(subs);
    const key = [-p.length, at, -subs.length, subs.map(s => s.loc).sort((a, b) => a - b), g.flatMap(x => x.locs)];
    if (!best || cmp(key, best.key) < 0) best = { key, p, at, g };
  }
  const { p, at, g } = best;
  return prefix(g, p.length === 1) + STEM[p.length] + (at === 1 ? 'yl' : `an-${at}-yl`);
};
// Every way of naming the molecule: each carbon chain, numbered from each end.
const candidates = memo(m => {
  const out = [];
  m.el.forEach((e, i) => { if (e === 'C') for (const p of paths(m, i, -1)) {
    let subs = subsOn(m, p);
    const oh = subs.filter(s => s.name === 'hydroxy').map(s => s.loc).sort((a, b) => a - b);
    subs = subs.filter(s => s.name !== 'hydroxy');
    const g = groups(subs), locs = subs.map(s => s.loc).sort((a, b) => a - b);
    // seniority: most OH on the chain, longest, lowest OH numbers, most branches, lowest numbers, then alphabetical
    out.push({ path: p, n: p.length, oh, subs, g, locs, key: [-oh.length, -p.length, oh, -subs.length, locs, g.flatMap(x => x.locs)] });
  } });
  return out.sort((a, b) => cmp(a.key, b.key));
});
const write = c => {
  const bare = c.n === 1 || (c.n === 2 && c.subs.length + c.oh.length === 1);
  const pre = prefix(c.g, bare), k = c.oh.length;
  if (!k) return pre + STEM[c.n] + 'ane';
  if (k === 1) return pre + STEM[c.n] + (bare ? 'anol' : `an-${c.oh[0]}-ol`);
  return pre + STEM[c.n] + (bare ? 'ane' : `ane-${c.oh.join(',')}-`) + MULT[k] + 'ol';
};
const best = m => { const c = candidates(m)[0]; return { ...c, name: write(c) }; };

/* ---------- reading a typed name ---------- */
const TRIVIAL = { isopropyl: 'propan-2-yl', isobutyl: '2-methylpropyl', 'sec-butyl': 'butan-2-yl', secbutyl: 'butan-2-yl', 'tert-butyl': '2-methylpropan-2-yl', tertbutyl: '2-methylpropan-2-yl', 't-butyl': '2-methylpropan-2-yl', neopentyl: '2,2-dimethylpropyl' };
const SIMPLE = { fluoro: 'F', chloro: 'Cl', bromo: 'Br', iodo: 'I', hydroxy: 'O' };
STEM.slice(1, 11).forEach((s, i) => SIMPLE[s + 'yl'] = i + 1);
const WORDS = Object.keys(SIMPLE).concat(Object.keys(TRIVIAL));
const NUMW = { di: 2, bis: 2, tri: 3, tris: 3, tetra: 4, tetrakis: 4, penta: 5, hexa: 6 };
const err = (rule, title, text) => { throw { err: { rule, title, text } }; };
const dist = (a, b) => { let r = [...Array(b.length + 1).keys()]; for (let i = 1; i <= a.length; i++) { let p = r[0]; r[0] = i; for (let j = 1; j <= b.length; j++) { const t = r[j]; r[j] = Math.min(r[j] + 1, r[j - 1] + 1, p + (a[i - 1] !== b[j - 1])); p = t; } } return r[b.length]; };
const clean = s => s.toLowerCase().replace(/[‐-―−]/g, '-').replace(/[\[{]/g, '(').replace(/[\]}]/g, ')').replace(/\s*([-,()])\s*/g, '$1').trim();
const nums = s => s.split(',').map(Number);

const readSub = (word) => {                                            // text of one substituent -> tree description
  if (word in SIMPLE) { const v = SIMPLE[word]; return typeof v === 'number' ? { n: v, at: 1, subs: [] } : { el: v }; }
  if (word in TRIVIAL) return { ...readSub(TRIVIAL[word]), trivial: word };
  const m = word.match(/^(.*?)(undec|dodec|meth|eth|prop|but|pent|hex|hept|oct|non|dec)(yl|an-(\d+)-yl)$/);
  if (!m) return null;
  let head = m[1], stem = m[2];
  const n = STEM.indexOf(stem), r = readPrefix(head, n);
  return { n, at: m[4] ? +m[4] : 1, subs: r.subs };
};
const readPrefix = (s, n, notes = []) => {                             // everything before the parent
  const subs = [], cites = []; let tail = null;
  while (s) {
    if (s[0] === '-') { s = s.slice(1); continue; }
    if (s[0] === ',') err('writing', 'There is a comma out of place', 'Commas only go between numbers, as in 2,3-dimethyl. Numbers and letters are joined by a hyphen.');
    let locs = null, m = s.match(/^\d+(?:,\d+)*/);
    if (m) {
      locs = nums(m[0]); s = s.slice(m[0].length);
      if (/^[-. ]\d/.test(s) || /^,/.test(s)) err('writing', 'Separate numbers with commas', 'Numbers next to each other take a comma, as in 2,3-dimethyl. The hyphen only goes between a number and a word.');
      if (!s || s === '-') { tail = locs; break; }
      if (s[0] === '-') s = s.slice(1); else if (/^[a-z(]/.test(s)) notes.push('A hyphen goes between a number and a word, as in 2-methyl.');
    }
    let word, inner = null, k = 1;
    const mw = s.match(/^(tetrakis|tris|bis|tetra|penta(?!n)|hexa(?!n)|tri|di)(?=[a-z(])/);
    if (mw) { k = NUMW[mw[1]]; s = s.slice(mw[1].length); if (s[0] === '-') s = s.slice(1); }
    if (s[0] === '(') {
      let d = 0, i = 0; for (; i < s.length; i++) { if (s[i] === '(') d++; if (s[i] === ')' && !--d) break; }
      if (d) err('writing', 'A bracket is not closed', 'Every opening bracket needs a closing one.');
      word = s.slice(1, i); s = s.slice(i + 1); inner = readSub(word);
    } else {
      const w = WORDS.concat(['propan-2-yl', 'butan-2-yl', 'pentan-2-yl', 'pentan-3-yl']).filter(x => s.startsWith(x)).sort((a, b) => b.length - a.length)[0];
      if (w) { word = w; s = s.slice(w.length); inner = readSub(w); }
      else word = s.match(/^[a-z]*/)[0] || s;
    }
    if (!inner) {
      const near = WORDS.map(w => [dist(word.slice(0, w.length + 1), w), w]).sort((a, b) => a[0] - b[0])[0];
      if (near && near[0] <= 2 && word.length > 3) err('writing', 'Check the spelling', `“${word}” is not a group I know. Did you mean “${near[1]}”?`);
      err('writing', 'I could not read part of that name', `I got stuck at “${word}”. This trainer knows alkyl groups, fluoro, chloro, bromo, iodo and hydroxy.`);
    }
    if (inner.trivial) notes.push(`“${inner.trivial}” is a common name. The systematic one is ${TRIVIAL[inner.trivial]}.`);
    const label = inner.trivial || word;
    if (locs && locs.length !== k) {
      if (k === 1) err('multiplier', `You gave ${locs.length} numbers for one ${label}`, `When the same group appears ${locs.length} times, say so: write ${BIS[locs.length] && /[\d(]/.test(word) ? BIS[locs.length] : MULT[locs.length]} in front of ${label}.`);
      err('multiplier', `“${mw[1]}” needs ${k} numbers`, `${mw[1]}${label} means ${k} ${label} groups, so it needs ${k} numbers, one for each. Repeat a number if two sit on the same carbon.`);
    }
    if (locs && locs.some((x, i) => i && x < locs[i - 1])) notes.push('Write the numbers of one group in rising order, as in 2,3 and not 3,2.');
    for (let i = 0; i < k; i++) subs.push({ loc: locs ? locs[i] : null, ...inner, label });
    cites.push({ label, name: inner.trivial ? TRIVIAL[inner.trivial] : word, k });
  }
  return { subs, cites, tail, notes };
};
const parse = raw => {
  try {
    const s = clean(raw), notes = [];
    if (!s) err('writing', 'Type a name first', 'For example 2-methylbutane.');
    if (/\s/.test(s)) { if (/(ane|ol)\b.*\s/.test(s)) err('writing', 'Write it as one word', 'These names have no spaces, as in 2-chlorobutane.'); notes.push('These names are written as one word, with no spaces.'); }
    const t = s.replace(/\s+/g, '');
    if (/en(e|-|ol)|yn(e|-|ol)|cyclo|oic|al$|one$|amin|ether|phen/.test(t.replace(/pent|hexan|heptan|dec/g, ''))) err('writing', 'That is another family of compound', 'Everything here is an open chain with single bonds only, with halogen atoms or OH groups on it.');
    const m = t.match(/^(.*)(meth|eth|prop|but|pent|hex|hept|oct|non|dec)(ane|anol|ane?-?(\d+(?:,\d+)*)-?(di|tri|tetra)?ol|ane(di|tri)ol)$/);
    if (!m) err('writing', 'I could not find the parent chain', 'The name should end in the chain, such as butane, or butan-2-ol when there is an OH.');
    let [, head, stem, end, ohl, ohm, ohm2] = m;
    if (stem === 'dec' && /(un|do)$/.test(head)) { stem = head.slice(-2) + stem; head = head.slice(0, -2); }
    if (stem === 'eth' && head.endsWith('m')) { stem = 'meth'; head = head.slice(0, -1); }
    const n = STEM.indexOf(stem), r = readPrefix(head, n, notes);
    let oh = [];
    if (end !== 'ane') {
      const k = NUMW[ohm || ohm2] || 1;
      if (ohl) oh = nums(ohl);
      else if (r.tail) { oh = r.tail; r.tail = null; notes.push(`The number now goes next to the ending: ${STEM[n]}an-${oh[0]}-ol.`); }
      else oh = Array(k).fill(null);
      if (oh.length !== k) err('multiplier', 'The OH count and its numbers do not match', `You wrote ${oh.length} number${oh.length > 1 ? 's' : ''} for ${k} OH group${k > 1 ? 's' : ''}. Two OH groups end in “diol”, with two numbers.`);
      if (k === 1 && /ane-/.test(end)) notes.push(`Drop the “e” before “ol”: ${STEM[n]}an-${oh[0]}-ol.`);
    }
    if (r.tail) err('writing', 'A number has no group after it', 'Each number must point to a group, as in 2-methyl.');
    const total = r.subs.length + oh.length, may = n === 1 || (n === 2 && total === 1);
    const fix = (x, what) => { if (x !== null) return x; if (may || (n === 2 && what === 'OH')) return 1;
      if (n === 3 && total === 1 && what === 'methyl') { return 2; }
      err('position', `Where is the ${what}?`, `Give the number of the carbon that carries it. On a chain of ${n} carbons there is more than one place it could be.`); };
    oh = oh.map(x => fix(x, 'OH')); r.subs.forEach(x => x.loc = fix(x.loc, x.label));
    // build it
    const g = mol(), chain = [atom(g, 'C')];
    for (let i = 1; i < n; i++) chain.push(atom(g, 'C', chain[i - 1]));
    const hang = (base, list) => list.forEach(x => {
      if (x.loc < 1 || x.loc > base.length) err('position', `There is no carbon ${x.loc} on this chain`, `${base === chain ? `“${stem}” is a chain of ${base.length} carbon${base.length > 1 ? 's' : ''}` : 'That branch is shorter'}, so the numbers stop at ${base.length}.`);
      const to = base[x.loc - 1];
      if (x.el) atom(g, x.el, to);
      else { // branch chain, joined at carbon x.at
        const b = []; b[x.at - 1] = atom(g, 'C', to);
        for (let i = x.at - 2; i >= 0; i--) b[i] = atom(g, 'C', b[i + 1]);
        for (let i = x.at; i < x.n; i++) b[i] = atom(g, 'C', b[i - 1]);
        x.subs.forEach(y => { if (y.loc === null) y.loc = 1; }); hang(b, x.subs);
      }
    });
    hang(chain, r.subs); oh.forEach(l => hang(chain, [{ loc: l, el: 'O' }]));
    const bad = g.adj.findIndex((a, i) => a.length > VAL[g.el[i]]);
    if (bad >= 0) { const at = chain.indexOf(bad) + 1; err('position', at ? `Carbon ${at} would have ${g.adj[bad].length} bonds` : 'A carbon would have five bonds', 'Carbon makes four bonds. Count again how many groups sit on that carbon.'); }
    return { m: g, chain, n, stem, oh: oh.sort((a, b) => a - b), subs: r.subs, cites: r.cites, notes: [...new Set(notes)] };
  } catch (e) { if (e && e.err) return e; throw e; }
};

/* ---------- comparing the typed name with the drawing ---------- */
const plural = (k, w) => `${k} ${w}${k === 1 ? '' : 's'}`;
const EL = { C: 'carbon', F: 'fluorine', Cl: 'chlorine', Br: 'bromine', I: 'iodine', O: 'OH group' };
const same = (a, b) => cmp(a, b) === 0;
const check = (target, raw) => {
  const p = parse(raw); if (p.err) return { ok: false, ...p.err };
  const cs = candidates(target), top = cs.filter(c => same(c.key, cs[0].key)), b = top[0], name = write(b);
  const hydroxy = p.subs.filter(s => s.el === 'O').length;
  const locs = p.subs.filter(s => s.el !== 'O').map(s => s.loc).sort((x, y) => x - y);
  const base = { parsed: p, name };
  const no = (rule, title, text, more) => ({ ok: false, ...base, rule, title, text, sameMol: true, ...more });

  if (canon(p.m) !== canon(target)) {
    const x = count(p.m), y = count(target), diff = [...new Set([...Object.keys(x), ...Object.keys(y)])].filter(e => (x[e] || 0) !== (y[e] || 0));
    const bad = (rule, title, text) => no(rule, title, text, { sameMol: false });
    if (diff.length) {
      const e = diff.includes('C') && diff.length === 1 ? 'C' : diff.find(d => d !== 'C');
      if (e === 'C') return bad('count', `Count the carbons again`, `Your name has ${plural(x.C, 'carbon')} in total. The drawing has ${y.C}. Every corner and every line end is a carbon.`);
      return bad('count', `Check the ${EL[e]}${e === 'O' ? 's' : ' atoms'}`, `Your name has ${x[e] || 'no'} ${e === 'O' ? 'OH group' : EL[e] + ' atom'}${x[e] === 1 ? '' : 's'}. The drawing has ${y[e] || 'none'}.`);
    }
    const mine = p.subs.filter(s => s.el !== 'O').map(s => s.trivial ? TRIVIAL[s.trivial] : s.label), key = l => [...l].sort().join();
    if (p.n === b.n && !hydroxy && p.oh.length === b.oh.length && key(mine) === key(b.subs.map(s => s.name))) {
      // right pieces, wrong places: was one end used for some groups and the other end for the rest?
      const all = [...p.subs.map((s, i) => [mine[i], s.loc]), ...p.oh.map(l => ['oh', l])];
      const flip = l => b.n + 1 - l;
      const real = [...b.subs.map(s => [s.name, s.loc]), ...b.oh.map(l => ['oh', l])];
      const tag = ([a, l]) => a + l;
      const mixed = [...Array(2 ** all.length).keys()].some(bits => bits && bits !== 2 ** all.length - 1 &&
        all.map(([a, l], i) => tag([a, bits >> i & 1 ? flip(l) : l])).sort().join() === real.map(tag).sort().join());
      if (mixed && all.length > 1) return bad('mixed', 'You counted from both ends', 'Each number is right from one end of the chain, but not from the same end. Pick one end, number the chain once, and read every group off that numbering.');
      return bad('position', 'Right pieces, wrong places', 'You found the correct chain and groups. At least one group sits on a different carbon. Put your finger on carbon 1 and count along to each group.');
    }
    return bad('position', 'That name is a different molecule', 'It has the same atoms, joined in another way, so it is an isomer. Compare the two drawings.');
  }

  // Same molecule. Is it the preferred name?
  const right = top.find(c => c.n === p.n && same(c.oh, p.oh) && same(c.locs, locs));
  if (hydroxy) return no('suffix', 'The OH belongs in the ending', 'An OH group outranks alkyl groups and halogens, so it is not written as hydroxy here. Change the ending of the chain name to “ol” and give the OH its number there.');
  if (p.n < b.n && p.oh.length === b.oh.length) return no('chain', 'There is a longer chain', `Your parent chain has ${plural(p.n, 'carbon')}. A longer one runs through this molecule. It can turn corners, so do not just read along the straight part.`);
  if (p.oh.length === b.oh.length && !same(p.oh, b.oh) && p.n === b.n) return no('numbering', 'Number from the other end', `The OH group decides the direction before anything else. You have it on carbon ${p.oh.join(' and ')}, and from the other end it gets a lower number.`);
  if (p.n === b.n && p.subs.length < b.subs.length) return no('chain', 'Right length, but another chain is preferred', `Two chains of ${p.n} carbons run through this molecule. Take the one with more groups on it. That also keeps each branch simple.`);
  if (p.n === b.n && !same(locs, b.locs)) {
    const i = locs.findIndex((l, j) => l !== b.locs[j]);
    return no('numbering', 'Number from the other end', `Your numbers in order are ${locs.join(', ')}. From the other end the set is lower at the ${['first', 'second', 'third', 'fourth', 'fifth'][i] || 'next'} place, and the first difference decides.`);
  }
  const names = p.cites.map(c => c.name);
  const mineG = groups(p.subs.map(s => ({ name: s.trivial ? TRIVIAL[s.trivial] : s.label, loc: s.loc }))).flatMap(x => x.locs);
  if (new Set(names).size < names.length) return no('multiplier', 'Join the repeated groups', 'The same group appears more than once. Write it once, with all its numbers, and di, tri or tetra in front.');
  if (right && !top.some(c => same(c.g.flatMap(x => x.locs), mineG)) && p.cites.length > 1)
    return no('numbering', 'A tie: the alphabet decides', 'Both ends give the same set of numbers. In a tie, the group that comes first in the alphabet gets the lower number.');
  const sorted = [...names].sort(alpha);
  const typed = p.cites.map(c => c.label);                              // isopropyl may be filed under i
  if (names.join() !== sorted.join() && typed.join() !== [...typed].sort(alpha).join()) {
    const i = names.findIndex((x, j) => x !== sorted[j]);
    return no('order', 'Put the groups in alphabetical order', `${sorted[i][0].toUpperCase() + sorted[i].slice(1)} comes before ${names[i]}. The order in the name follows the alphabet, not the numbers, and di, tri and tetra do not count.`);
  }
  return { ok: true, ...base, notes: p.notes };
};

/* ---------- layout ---------- */
const layout = (m, spine, rnd = Math.random) => {
  const R = Math.PI / 180, cross = (a, b, c, d) => { const f = (p, q, r) => (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0]); return f(a, b, c) * f(a, b, d) < 0 && f(c, d, a) * f(c, d, b) < 0; };
  for (let t = 0; t < 300; t++) {
    const P = []; const on = new Set(spine);
    const go = (i, from, dir, turn) => {
      const kids = m.adj[i].filter(j => j !== from), next = on.has(i) ? kids.find(j => on.has(j)) : undefined;
      const rest = kids.filter(j => j !== next).sort(() => rnd() - .5);
      const put = (j, a, tn) => { P[j] = [P[i][0] + Math.cos(a * R), P[i][1] + Math.sin(a * R)]; go(j, i, a, tn); };
      if (next !== undefined) {
        put(next, dir + 60 * turn, -turn);
        const a = from === -1 ? [[-60], [-60, 0].map(x => x - 30), [-150, -90, -30]][rest.length - 1] || [] : rest.length === 1 ? [-60] : [-20, -100];
        rest.forEach((j, k) => put(j, dir + a[k] * turn, rnd() < .5 ? 1 : -1));
      } else {
        const s = rnd() < .5 ? 1 : -1, a = [[60 * (on.has(i) ? turn : s)], [60, -60], [0, 80, -80], [0, 90, 180, -90]][rest.length - 1] || [];
        rest.forEach((j, k) => put(j, dir + a[k], rnd() < .5 ? 1 : -1));
      }
    };
    P[spine[0]] = [0, 0]; go(spine[0], -1, spine.length > 1 ? 30 : 0, -1);
    let ok = true;
    for (let i = 0; i < P.length && ok; i++) for (let j = i + 1; j < P.length; j++) if (Math.hypot(P[i][0] - P[j][0], P[i][1] - P[j][1]) < (m.adj[i].includes(j) ? .5 : .82)) { ok = false; break; }
    if (ok) { const B = []; m.adj.forEach((a, i) => a.forEach(j => j > i && B.push([i, j]))); ok = !B.some(([a, b], x) => B.some(([c, d], y) => y > x && new Set([a, b, c, d]).size === 4 && cross(P[a], P[b], P[c], P[d]))); }
    if (ok) return P;
  }
  return null;
};

/* ---------- questions ---------- */
const SETS = { alkane: ['C'], halo: ['C', 'X'], alcohol: ['C', 'O'], mix: ['C', 'X', 'O'] };
const pick = (a, r) => a[Math.floor(r() * a.length)];
const make = (set, rnd = Math.random) => {
  for (let t = 0; t < 2000; t++) {
    const m = mol(), n = 4 + Math.floor(rnd() * 4), sp = [atom(m, 'C')];
    for (let i = 1; i < n; i++) sp.push(atom(m, 'C', sp[i - 1]));
    const add = (i, el) => m.adj[i].length < VAL[m.el[i]] ? atom(m, el, i) : null;
    const branch = 1 + Math.floor(rnd() * 3) - (set === 'alkane' ? 0 : rnd() < .5 ? 1 : 0);
    for (let i = 0; i < branch; i++) { let a = add(sp[1 + Math.floor(rnd() * (n - 2))], 'C'); if (a !== null && rnd() < .35) { a = add(a, 'C'); if (a !== null && rnd() < .2) add(a, 'C'); } }
    if (SETS[set].includes('X')) for (let i = 0, k = 1 + Math.floor(rnd() * 2); i < k; i++) add(pick(sp, rnd), pick(['F', 'Cl', 'Cl', 'Br', 'Br', 'I'], rnd));
    if (SETS[set].includes('O')) add(pick(sp, rnd), 'O');
    const cs = m.el.filter(e => e === 'C').length, b = best(m), e = count(m);
    if (cs > 10 || b.subs.length < 1 || b.subs.length > 4 || b.subs.some(s => /\d|\(/.test(s.name) || !(s.name in SIMPLE))) continue;
    if (SETS[set].includes('O') !== b.oh.length > 0 || SETS[set].includes('X') !== !!(e.F || e.Cl || e.Br || e.I)) continue;
    const P = layout(m, sp, rnd); if (!P) continue;
    return { m, P, spine: sp, ...traits(m, sp, b), name: b.name };
  }
};
const traits = (m, spine, b) => {                                      // which rules does this molecule test?
  const on = new Set(spine), rev = b.locs.map(l => b.n + 1 - l).sort((x, y) => x - y), t = [];
  if (!b.path.every(a => on.has(a))) t.push('chain');
  if (!same(rev, b.locs) || (b.oh.length && !same(b.oh.map(l => b.n + 1 - l), b.oh))) t.push('numbering');
  if (b.g.length > 1) t.push('order');
  if (b.g.some(g => g.locs.length > 1)) t.push('multiplier');
  if (b.subs.length + b.oh.length > 1) t.push('mixed', 'position');
  if (b.oh.length) t.push('suffix');
  return { traits: t, answer: b };
};
return { mol, atom, canon, smiles, candidates, best, write, parse, check, layout, make, count, traits };
})();
if (typeof module !== 'undefined') module.exports = NC;
