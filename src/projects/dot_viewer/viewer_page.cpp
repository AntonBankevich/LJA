#include "viewer_page.hpp"

namespace dot_viewer {
    const char *const VIEWER_PAGE = R"PAGE(<!doctype html>
<html>
<head>
<meta charset="utf-8">
<title>Dot viewer</title>
<style>
  * { box-sizing: border-box; }
  body { margin: 0; font: 14px system-ui, sans-serif; display: flex; flex-direction: column; height: 100vh; background: #fafafa; }
  #controls { padding: 8px 12px; border-bottom: 1px solid #ccc; background: #fff; display: flex; flex-wrap: wrap; gap: 8px; align-items: center; }
  #controls textarea { width: 380px; height: 34px; font: 13px monospace; resize: vertical; }
  #controls input[type=number] { width: 70px; }
  #controls label { display: flex; align-items: center; gap: 4px; }
  .sep { width: 1px; align-self: stretch; background: #ddd; }
  #nav { padding: 4px 12px; background: #fff; border-bottom: 1px solid #eee; display: flex; gap: 16px; align-items: center; flex-wrap: wrap; font-size: 13px; }
  #crumbs a { color: #1f4e79; cursor: pointer; text-decoration: underline; }
  #legend { display: flex; gap: 12px; align-items: center; color: #444; margin-left: auto; }
  .sw { display: inline-block; width: 22px; height: 14px; vertical-align: middle; margin-right: 4px; border: 1px solid #333; }
  .sw.l2 { background: #9dc3e6; border-radius: 4px; outline: 1px solid #333; outline-offset: 1px; }
  .sw.l1 { background: #f4b183; clip-path: polygon(30% 0, 70% 0, 100% 30%, 100% 70%, 70% 100%, 30% 100%, 0 70%, 0 30%); border: none; }
  .sw.l0 { background: #fff; border-radius: 50%; }
  .sw.ctx { background: #eee; border-style: dashed; }
  .sw.fr { background: yellow; border-radius: 50%; }
  #status { padding: 4px 12px; font-size: 13px; color: #333; border-bottom: 1px solid #eee; background: #fff; min-height: 24px; }
  #status.error { color: #b00020; }
  #main { flex: 1; display: flex; min-height: 0; }
  #side { width: 300px; flex: none; overflow: auto; border-right: 1px solid #ccc; background: #fff; font-size: 13px; }
  #side h3 { margin: 8px 10px 4px; font-size: 13px; color: #555; }
  #files { border-bottom: 2px solid #ccc; padding-bottom: 6px; }
  #files .file { padding: 3px 10px; cursor: pointer; border-bottom: 1px solid #f0f0f0; word-break: break-all; }
  #files .file:hover { background: #f3f7fb; }
  #files .file.loaded::before { content: '\25CF '; color: #4a7fb5; }
  #files .file.active { background: #ffe08a; font-weight: 600; box-shadow: inset 4px 0 0 #e0a000; }
  #files .file small { color: #777; font-weight: normal; }
  #files details { margin-left: 10px; }
  #files summary { padding: 3px 4px; cursor: pointer; color: #333; font-weight: 600; user-select: none; }
  #files summary small { color: #888; font-weight: normal; }
  #files summary.hasActive { color: #a06800; }
  #files details > .file, #files details > details { margin-left: 8px; border-left: 1px solid #e4e4e4; }
  #files .changed { color: #b00020; font-weight: 600; }
  #files .file button { margin-left: 6px; padding: 1px 6px; font-size: 12px; }
  #files .open { display: flex; gap: 4px; padding: 6px 10px 0; }
  #files .open input { flex: 1; min-width: 0; font: 12px monospace; }
  #places .place { padding: 5px 10px; cursor: pointer; border-bottom: 1px solid #f0f0f0; }
  #places .place:hover { background: #f3f7fb; }
  #places .place.active { background: #dbe8f5; font-weight: 600; }
  #places .place small { color: #777; font-weight: normal; }
  #view { flex: 1; overflow: auto; cursor: grab; position: relative; }
  #view.dragging { cursor: grabbing; }
  #view svg { display: block; }
  #view g.node.clickable { cursor: pointer; }
  #view g.node.clickable:hover polygon, #view g.node.clickable:hover ellipse, #view g.node.clickable:hover path { stroke: #e65100; stroke-width: 3; }
  #view g.node.pickable { cursor: pointer; }
  #view g.node.pickable:hover polygon, #view g.node.pickable:hover ellipse, #view g.node.pickable:hover path { stroke: #1f4e79; stroke-width: 3; }
  #view g.node.picked polygon, #view g.node.picked ellipse, #view g.node.picked path { stroke: #e65100; stroke-width: 4; }
  #view g.node.pulse polygon, #view g.node.pulse ellipse, #view g.node.pulse path { stroke: #e65100; stroke-width: 6; }
  #refResize { height: 6px; flex: none; cursor: ns-resize; background: #e4e4e4; border-top: 1px solid #ccc; }
  #refResize:hover { background: #c8d6e5; }
  #refPanel { height: 220px; flex: none; display: flex; flex-direction: column; background: #fff; min-height: 0; }
  #refBar { padding: 3px 12px; display: flex; gap: 8px; align-items: center; font-size: 13px; border-bottom: 1px solid #eee; flex-wrap: wrap; }
  #refBar b { color: #333; }
  #refBar button { padding: 1px 8px; }
  #refInfo { color: #555; }
  #refHelp { color: #888; margin-left: auto; font-size: 12px; }
  #refView { flex: 1; overflow-x: hidden; overflow-y: auto; cursor: grab; position: relative; min-height: 0; }
  #refView.dragging { cursor: grabbing; }
  #refView svg { display: block; }
  #refView .mark { cursor: pointer; }
  #refView .mark:hover { stroke: #e65100; stroke-width: 2; }
  #busy { position: fixed; top: 50%; left: 50%; transform: translate(-50%, -50%); background: #000b; color: #fff; padding: 12px 20px; border-radius: 6px; display: none; text-align: center; }
  button { padding: 4px 10px; }
  /* Timeline mode (an operation log is the current file): the fold controls give way to the part controls. */
  body.timeline .foldOnly { display: none !important; }
  body:not(.timeline) .tlOnly { display: none !important; }
  #tlBar { padding: 4px 12px; background: #f3f9f4; border-bottom: 1px solid #cfe3d3; display: flex; gap: 10px; align-items: center; flex-wrap: wrap; font-size: 13px; }
  #tlBar b { color: #1b5e20; }
  #tlBar small { color: #555; }
  #tlBar button { padding: 2px 10px; }
  #tlNext { font-weight: 600; }
  #view .tlBtn { cursor: pointer; }
  #view .tlBtn circle { fill: #fff; stroke: #1a9850; stroke-width: 1.5; }
  #view .tlBtn text { fill: #1a9850; font-weight: 700; pointer-events: none; }
  #view .tlBtn:hover circle { fill: #1a9850; }
  #view .tlBtn:hover text { fill: #fff; }
  #view g.node.tlRemoved polygon, #view g.node.tlRemoved ellipse, #view g.node.tlRemoved path { stroke: #2e75b6; stroke-width: 6; }
  #view g.node.tlNb polygon, #view g.node.tlNb ellipse, #view g.node.tlNb path { stroke: #e65100; stroke-width: 4; stroke-dasharray: 6 3; }
  #view g.node.tlFirst polygon, #view g.node.tlFirst ellipse, #view g.node.tlFirst path { stroke: #7b1fa2; stroke-width: 6; stroke-dasharray: 2 3; }
  #view .tlBtn.tlAfter circle { stroke: #7b1fa2; }
  #view .tlBtn.tlAfter text { fill: #7b1fa2; }
  #view .tlBtn.tlAfter:hover circle { fill: #7b1fa2; }
  /* The side panel has two modes: Timeline (operation logs and path presets) and Pictures (dot files). */
  #modeTabs { display: flex; position: sticky; top: 0; z-index: 2; background: #fff; border-bottom: 2px solid #ccc; }
  #modeTabs button { flex: 1; padding: 7px 4px; border: none; border-bottom: 3px solid transparent; background: #f4f4f4;
                     font-size: 13px; font-weight: 600; color: #555; cursor: pointer; }
  #modeTabs button.on { background: #fff; color: #1b5e20; border-bottom-color: #2e7d32; }
  #modeTabs button#modePic.on { color: #8a5a00; border-bottom-color: #e0a000; }
  #modeTabs button:disabled { color: #bbb; cursor: default; }
  body.sidePic #tlSide, body:not(.sidePic) #picSide { display: none; }
  #tlLogs .log { padding: 4px 10px; cursor: pointer; border-bottom: 1px solid #f0f0f0; word-break: break-all; }
  #tlLogs .log:hover { background: #f3f9f4; }
  #tlLogs .log.active { background: #e3f1e5; font-weight: 600; box-shadow: inset 4px 0 0 #2e7d32; }
  #tlLogs .log small { color: #777; font-weight: normal; }
  #tlLogs p, #contigs p { margin: 4px 10px; color: #666; font-size: 12px; }
  #contigs .filter { display: block; width: calc(100% - 20px); margin: 4px 10px; font: 12px sans-serif; box-sizing: border-box; }
  #contigs details { margin-left: 6px; }
  #contigs summary { padding: 3px 4px; cursor: pointer; font-weight: 600; color: #333; user-select: none; }
  #contigs summary small { color: #888; font-weight: normal; }
  #contigs .contig { padding: 3px 10px 3px 14px; cursor: pointer; border-bottom: 1px solid #f0f0f0; white-space: nowrap;
                     overflow: hidden; text-overflow: ellipsis; }
  #contigs .contig:hover { background: #f3f9f4; }
  #contigs .contig.active { background: #e3f1e5; font-weight: 600; box-shadow: inset 4px 0 0 #2e7d32; }
  #contigs .contig small { color: #777; font-weight: normal; }
  #contigs .kind { display: inline-block; min-width: 44px; font-size: 11px; color: #fff; border-radius: 3px; padding: 0 4px;
                   margin-right: 4px; text-align: center; background: #888; }
  #contigs .kind.gap { background: #c62828; }
  #contigs .kind.brk { background: #6a1b9a; }
  #contigs .kind.repeat { background: #1565c0; }
</style>
</head>
<body>
<div id="controls">
  <button id="top" class="foldOnly" title="Show the fully folded graph">Folded graph</button>
  <label class="foldOnly" title="Vertices at least this long are cut when folding. Enter or Folded graph refolds.">long &ge; <input id="longThr" type="number" min="0" step="1000" style="width:90px"></label>
  <label class="foldOnly" title="Leave out top-level vertices that have no edges"><input id="hideIsolated" type="checkbox" checked> hide isolated</label>
  <span class="sep foldOnly"></span>
  <select id="mode" class="foldOnly">
    <option value="vertex">Around vertex</option>
    <option value="path">Along path</option>
  </select>
  <label class="tlOnly" title="The moment of the run to start from: the graph as dumped at the start of this part">start at <select id="tlPart" style="max-width:300px"></select></label>
  <textarea id="query" placeholder="Vertex ids / labels / tooltips. Path: tokens separated by spaces, commas or ->"></textarea>
  <label>radius <input id="radius" type="number" min="0" value="1"></label>
  <label>limit <input id="limit" type="number" min="1" value="300"></label>
  <label class="foldOnly"><input id="highlight" type="checkbox" checked> highlight path</label>
  <button id="draw">Draw</button>
  <span class="sep"></span>
  <label>engine <select id="engine">
    <option>dot</option><option>neato</option><option>fdp</option><option>sfdp</option><option>twopi</option><option>circo</option>
  </select></label>
  <button id="back" disabled>Back</button>
  <button id="zoomIn">+</button>
  <button id="zoomOut">&minus;</button>
  <button id="fit">Fit</button>
  <button id="dlSvg" disabled>SVG</button>
  <button id="dlDot" disabled>DOT</button>
</div>
<div id="nav">
  <span id="crumbs"></span>
  <span id="legend" class="foldOnly">
    <span><span class="sw l2"></span>level 2: unbranching path</span>
    <span><span class="sw l1"></span>level 1: local component</span>
    <span><span class="sw l0"></span>original vertex</span>
    <span><span class="sw ctx"></span>context</span>
    <span><span class="sw fr"></span>has hidden neighbours (original view)</span>
  </span>
  <span id="tlLegend" class="tlOnly" style="display:flex;gap:12px;margin-left:auto;color:#444">
    <span><b style="color:#1a9850">&#x21E7;</b> advance the vertex (hover: blue = removed, dashed orange = neighbours involved)</span>
    <span><span class="sw" style="border:3px solid #1a9850"></span>created by the last step</span>
    <span><span class="sw fr"></span>has hidden neighbours: click to add them</span>
  </span>
</div>
<div id="tlBar" class="tlOnly">
  <b id="tlPartName">no picture yet</b><small id="tlPartInfo"></small>
  <button id="tlUndo" title="Undo the last step (advance, part change or added vertices)">Undo</button>
  <button id="tlAll" title="Apply every event that can be applied at an inner vertex of the picture, again and again, until none is left (at most 2000)">Advance all in picture</button>
  <button id="tlNext"></button>
</div>
<div id="status"></div>
<div id="main"><div id="side">
  <div id="modeTabs">
    <button id="modeTl" title="Operation logs: pictures that can be moved forward along the run">Timeline</button>
    <button id="modePic" title="Dot files: fixed pictures (folded when large)">Pictures</button>
  </div>
  <div id="tlSide"><div id="tlLogs"></div><div id="contigs"></div></div>
  <div id="picSide"><div id="files"></div><div id="places"></div></div>
</div><div id="view"></div></div>
<div id="refResize" title="Drag to resize the reference panel"></div>
<div id="refPanel">
  <div id="refBar">
    <b>Reference</b><span id="refInfo"></span>
    <button id="refZoomIn" title="Zoom in">+</button>
    <button id="refZoomOut" title="Zoom out">&minus;</button>
    <button id="refFit" title="Show the whole reference">Fit</button>
    <button id="refClear" title="Clear the highlighted alignments">Clear</button>
    <span id="refHelp">drag / shift+wheel: pan &middot; ctrl+wheel: zoom &middot; click a stretch: show its vertex in the graph &middot; click a vertex in the graph: highlight its stretches (orange)</span>
  </div>
  <div id="refView"></div>
</div>
<div id="busy">Rendering&hellip;<br><small id="busyNote"></small></div>
<script>
(function () {
  const $ = id => document.getElementById(id);
  const view = $('view');
  let state = null;          // last successful response, plus .trail (folded views leading to it)
  const history = [];        // previous states for Back
  let scale = 1;
  let baseSize = null;       // natural svg size in px

  function setStatus(text, isError) {
    $('status').textContent = text;
    $('status').className = isError ? 'error' : '';
  }

  async function post(url, params, note) {
    $('busyNote').textContent = note || '';
    $('busy').style.display = 'block';
    try {
      const resp = await fetch(url, { method: 'POST', body: new URLSearchParams(params) });
      const text = await resp.text();
      try { return JSON.parse(text); } catch (e) { return { ok: false, message: text }; }
    } catch (e) {
      return { ok: false, message: String(e) };
    } finally {
      $('busy').style.display = 'none';
    }
  }

  function applyScale() {
    const svg = view.querySelector('svg');
    if (!svg || !baseSize) return;
    svg.setAttribute('width', baseSize.w * scale);
    svg.setAttribute('height', baseSize.h * scale);
  }

  function viewName(v) { return v === 'top' ? 'Folded graph' : v; }

  function renderCrumbs() {
    const crumbs = $('crumbs');
    crumbs.innerHTML = '';
    const trail = state.trail || [];
    trail.forEach((v, i) => {
      if (i > 0) crumbs.append(' › ');
      if (i === trail.length - 1 && state.kind === 'fold') {
        const b = document.createElement('b'); b.textContent = viewName(v); crumbs.append(b);
      } else {
        const a = document.createElement('a'); a.textContent = viewName(v);
        a.onclick = () => openFold(v, trail.slice(0, i), null, state.foldLong);
        crumbs.append(a);
      }
    });
    if (state.kind === 'orig') {
      if (trail.length) crumbs.append(' › ');
      const b = document.createElement('b');
      b.textContent = state.origLabel ? state.origLabel + ' (original graph)' : 'original graph';
      crumbs.append(b);
    }
  }

  function show(newState, anchor) {
    // anchor: {id, x, y} screen position of an svg node to keep fixed across the re-render
    state = newState;
    view.innerHTML = state.svg.substring(state.svg.indexOf('<svg'));
    const svg = view.querySelector('svg');
    const vb = svg.viewBox.baseVal;
    baseSize = vb && vb.width ? { w: vb.width * 4 / 3, h: vb.height * 4 / 3 } : { w: svg.width.baseVal.value, h: svg.height.baseVal.value };
    applyScale();
    const frontier = new Set(state.frontier);
    for (const g of view.querySelectorAll('g.node')) {
      const kind = g.id.charAt(0), idx = parseInt(g.id.substring(1));
      // Folded views: everything opens something. Original view: yellow vertices expand, the others show their
      // reference alignments.
      if (state.kind === 'fold' || (kind === 'v' && frontier.has(idx))) g.classList.add('clickable');
      else if (kind === 'v') g.classList.add('pickable');
      if (kind === 'v' && ref.picked !== null && (idx === ref.picked || idx === ref.pickedTwin)) g.classList.add('picked');
    }
    if (anchor) {
      const el = document.getElementById(anchor.id);
      if (el) {
        const r = el.getBoundingClientRect();
        view.scrollLeft += r.left + r.width / 2 - anchor.x;
        view.scrollTop += r.top + r.height / 2 - anchor.y;
      }
    }
    let text;
    if (state.kind === 'timeline') {
      tlDecorate();
      text = state.message + ' ' + state.nodes.length + ' vertices drawn, ' + state.buttons.length + ' can be advanced (⇧), ' +
             state.frontier.length + ' with hidden neighbours (yellow).';
    } else if (state.kind === 'fold') {
      text = state.message + ' Click a folded vertex to open it, an original vertex to explore it in the original graph.';
    } else {
      text = state.nodes.length + ' vertices drawn, ' + state.frontier.length + ' with hidden neighbours (yellow).';
      if (state.truncated) text += ' Truncated by the vertex limit.';
      if (state.message) text += ' ' + state.message;
    }
    setStatus(text, false);
    renderCrumbs();
    $('back').disabled = history.length === 0 || state.kind === 'timeline';
    $('dlSvg').disabled = $('dlDot').disabled = false;
    refRender();
  }

  function common() {
    return { limit: $('limit').value, engine: $('engine').value };
  }

  function push(res, trail, anchor, resetView) {
    if (state) history.push(state);
    res.trail = trail;
    if (resetView) scale = 1;
    show(res, anchor);
    if (resetView) { view.scrollLeft = 0; view.scrollTop = 0; }
  }

  // Folded views, components and paths are numbered per threshold, so every state remembers the one it used.
  async function openFold(v, parentTrail, anchor, thr) {
    const params = { view: v, engine: $('engine').value, hide_isolated: $('hideIsolated').checked ? '1' : '0' };
    if (thr !== undefined && thr !== null && thr !== '') params.long = thr;
    const res = await post('/api/fold', params,
                           v === 'top' ? 'the full folded graph can take a minute the first time' : '');
    if (!res.ok) { setStatus(res.message, true); return; }
    res.foldLong = res.long;
    if ($('longThr').value === '') $('longThr').value = res.long;
    push(res, parentTrail.concat([v]), anchor, !anchor);
  }

  function openTop() { openFold('top', [], null, $('longThr').value); }

  async function draw() {
    if (tl.on) { tlStart(); return; }
    const res = await post('/api/query', Object.assign(common(), {
      mode: $('mode').value, query: $('query').value, radius: $('radius').value,
      highlight: $('highlight').checked ? '1' : '0'
    }));
    if (!res.ok) { setStatus(res.message, true); return; }
    push(res, [], null, true);
  }

  async function openOriginal(idx) {
    const res = await post('/api/query', Object.assign(common(), { mode: 'index', query: String(idx) }));
    if (!res.ok) { setStatus(res.message, true); return; }
    res.foldLong = state.foldLong;
    push(res, state.trail || [], null, true);
  }

  async function openComponent(idx) {
    const res = await post('/api/query', Object.assign(common(), { mode: 'component', query: String(idx), long: state.foldLong }));
    if (!res.ok) { setStatus(res.message, true); return; }
    res.origLabel = 'C' + idx;
    res.foldLong = state.foldLong;
    push(res, state.trail || [], null, true);
  }

  async function expand(idx, anchor) {
    if (state.kind === 'timeline') { tlStep('expand', { vertex: idx }, anchor); return; }
    const res = await post('/api/expand', Object.assign(common(), {
      nodes: state.nodes.join(','), highlight: state.highlight.join(','), vertex: idx
    }));
    if (!res.ok) { setStatus(res.message, true); return; }
    res.origLabel = state.origLabel;
    res.foldLong = state.foldLong;
    push(res, state.trail, anchor, false);
  }

  // ---------------------------------------------------------------------------------------------------------------
  // Timeline mode: the current file is an operation log. A picture is a server-side session: a part of the run plus
  // the events of that part applied so far, and the vertices drawn. Inner vertices whose removal event can be applied
  // now carry a ⇧ button; hovering it marks the vertices the event removes (blue) and the neighbours it involves
  // (dashed orange), clicking applies it (with its reverse-complement mirror). The bar above moves the whole picture:
  // undo, every applicable event in the picture, or the rest of the part (multiplexing, read correction, cleaning and
  // merging, depending on the next part).
  const tl = { on: false, info: null, session: 0 };

  function tlEnter(on) {
    tl.on = on;
    tl.session = 0;
    document.body.classList.toggle('timeline', on);
    $('query').placeholder = on ? 'Vertex ids and/or reference windows contig:from-to (spaces between)' :
                                  'Vertex ids / labels / tooltips. Path: tokens separated by spaces, commas or ->';
    $('tlPartName').textContent = 'no picture yet';
    $('tlPartInfo').textContent = '';
    for (const b of ['tlUndo', 'tlAll', 'tlNext']) $(b).disabled = true;
    $('tlNext').textContent = 'Next part';
  }

  async function tlLoadInfo() {
    let res = null;
    try { res = await (await fetch('/api/tl/info')).json(); } catch (e) { res = null; }
    if (!res || !res.ok) { setStatus(res ? res.message : 'Can not read the operation log', true); return; }
    tl.info = res;
    const sel = $('tlPart');
    sel.innerHTML = '';
    let stage = null, group = null;
    res.parts.forEach((p, i) => {
      if (p.stage !== stage) { stage = p.stage; group = el('optgroup'); group.label = stage; sel.append(group); }
      const o = el('option', '', p.name + ' (' + p.vertices.toLocaleString('en-US') + ' vertices, ' +
                                  p.events.toLocaleString('en-US') + ' events)');
      o.value = i;
      group.append(o);
    });
    renderPresets(res);
    setStatus(res.contigs.length
              ? 'Operation log loaded. Click a path of interest on the left to draw it at the chosen "start at" part, ' +
                'or give vertex ids / windows path:from-to and press Draw.'
              : 'Operation log loaded. Choose the part to start at, give vertex ids and press Draw.', false);
  }

  // The paths of interest as presets grouped by chromosome: the places given with --places (names
  // <chrom>_<from>_<to>_<kind>, drawn as the reference window chrom:from-to of a --reference run), otherwise the
  // tracked paths of a --paths run (named the same way, drawn whole). Clicking one draws it at the chosen part (the
  // server narrows it to its first `limit` vertices if needed); the query box then shows the window drawn, to edit
  // and Draw again.
  function renderPresets(info) {
    const panel = $('contigs');
    panel.innerHTML = '';
    const usePlaces = !!(info.places && info.places.length);
    const entries = usePlaces ? info.places.map(n => [n, 0]) : info.contigs;
    if (!entries.length) {
      panel.append(el('p', '', 'No paths of interest in this log (a run with --paths has them): start from vertex ids.'));
      return;
    }
    const chromRank = c => {
      const s = c.replace(/^chr/, '');
      return /^\d+$/.test(s) ? +s : ({ X: 100, Y: 101, M: 102 }[s] || 200);
    };
    const groups = new Map();
    for (const [name, len] of entries) {
      const m = /^(chr[^_]+)_(\d+)_(\d+)_(.+)$/.exec(name);
      if (usePlaces && !m) continue;
      const p = m ? { name, len: usePlaces ? +m[3] - +m[2] : len, chrom: m[1], from: +m[2], to: +m[3], kind: m[4] }
                  : { name, len, chrom: 'other', from: 0, to: len, kind: '' };
      p.window = usePlaces ? p.chrom + ':' + p.from + '-' + p.to : name + ':0-' + len;
      if (!groups.has(p.chrom)) groups.set(p.chrom, []);
      groups.get(p.chrom).push(p);
    }
    const order = [...groups.keys()].sort((a, b) => chromRank(a) - chromRank(b) || a.localeCompare(b));
    let openState = {};
    try { openState = JSON.parse(localStorage.getItem('dotViewerPresetGroups') || '{}'); } catch (e) {}
    const saveOpen = () => { try { localStorage.setItem('dotViewerPresetGroups', JSON.stringify(openState)); } catch (e) {} };
    const mb = x => (x / 1e6).toFixed(2);
    panel.append(el('h3', '', (usePlaces ? 'Places of interest (' : 'Paths of interest (') + entries.length + ')'));
    const filter = el('input', 'filter');
    filter.placeholder = 'filter, e.g. chr16 or repeat';
    panel.append(filter);
    panel.append(el('p', '', 'Click a path to draw it at the "start at" part above.'));
    const all = [];
    for (const chrom of order) {
      const list = groups.get(chrom).sort((a, b) => a.from - b.from);
      const det = el('details');
      det.open = !!openState[chrom];
      const sum = el('summary');
      const count = el('small', '', '(' + list.length + ')');
      sum.append(chrom + ' ', count);
      det.append(sum);
      det.addEventListener('toggle', () => { if (!filter.value) { openState[chrom] = det.open; saveOpen(); } });
      const items = list.map(p => {
        const item = el('div', 'contig' + (p.name === tl.preset ? ' active' : ''));
        if (p.kind) item.append(el('span', 'kind ' + p.kind, p.kind));
        item.append(p.chrom === 'other' ? p.name : mb(p.from) + '–' + mb(p.to) + ' Mb', ' ',
                    el('small', '', '(' + Math.round(p.len / 1000) + ' kb)'));
        item.title = p.name + ': click to draw the whole path';
        item.dataset.name = p.name;
        item.onclick = () => runPreset(p.name, p.window);
        det.append(item);
        all.push({ item, det, text: p.name.toLowerCase() });
        return item;
      });
      det.dataset.total = items.length;
      det._count = count;
      panel.append(det);
    }
    filter.addEventListener('input', () => {
      const q = filter.value.trim().toLowerCase();
      const shown = new Map();
      for (const a of all) {
        const ok = !q || q.split(/\s+/).every(w => a.text.includes(w));
        a.item.style.display = ok ? '' : 'none';
        if (ok) shown.set(a.det, (shown.get(a.det) || 0) + 1);
      }
      for (const det of panel.querySelectorAll('details')) {
        const n = shown.get(det) || 0;
        det.style.display = n ? '' : 'none';
        det._count.textContent = '(' + (q ? n + ' of ' + det.dataset.total : det.dataset.total) + ')';
        det.open = q ? true : !!openState[det.querySelector('summary').firstChild.textContent.trim()];
      }
    });
  }

  // Draws a path of interest (its window contig:from-to) from the operation log (switching to the log first if a
  // picture is shown).
  async function runPreset(name, win) {
    if (!tl.on) {
      const log = filesState && filesState.loaded.find(f => f.timeline);
      if (!log) { setStatus('Open the operation log first.', true); return; }
      await switchTo('/api/select', { id: log.id });
      if (!tl.on) return;
    }
    tl.preset = name;
    for (const it of document.querySelectorAll('#contigs .contig'))
      it.classList.toggle('active', it.dataset.name === name);
    $('query').value = win;
    $('radius').value = 0;
    await tlStart();
  }

  // The label of the button finishing the part, from what the next part is.
  function tlNextLabel(p) {
    if (!p.next) return null;
    const slash = p.next.indexOf('/'), stage = p.next.substring(0, slash), name = p.next.substring(slash + 1).replace(/^\d+_/, '');
    if (stage !== p.stage) return 'Finish ' + p.stage + ' ▸ ' + stage;
    if (/_multiplexed$/.test(name)) return 'Finish multiplexing ▸ ' + name;
    if (/_corrected$/.test(name)) return 'Apply read correction ▸ ' + name;
    if (/^pass_\d+$/.test(name)) return 'Apply cleaning & merging ▸ ' + name;
    return 'Finish part ▸ ' + name;
  }

  function tlBar(res) {
    const p = res.part;
    $('tlPartName').textContent = 'Part ' + (p.index + 1) + '/' + p.count + ': ' + p.stage + '/' + p.name;
    $('tlPartInfo').textContent = p.events.toLocaleString('en-US') + ' events in this part · ' +
      (p.pendingInPicture ? p.pendingInPicture + ' vertices of the picture still change in it'
                          : 'no vertex of the picture changes in it any more') +
      ' · ' + p.steps + ' events taken here';
    $('tlUndo').disabled = !res.undo;
    $('tlUndo').textContent = 'Undo' + (res.undo ? ' (' + res.undo + ')' : '');
    $('tlAll').disabled = !res.buttons.length;
    const label = tlNextLabel(p);
    $('tlNext').disabled = !label;
    $('tlNext').textContent = label || 'Last part';
    $('tlNext').title = label ? 'Apply the rest of this part (in log order; vertices of the picture are followed) ' +
                                'and move to ' + p.next : '';
  }

  // ⇧ buttons at the top right corner of every advanceable vertex, in the coordinates of the graph group.
  function tlDecorate() {
    const svgNS = 'http://www.w3.org/2000/svg';
    const byVertex = new Map(state.buttons.map(b => [b.v, b]));
    for (const g of view.querySelectorAll('g.node')) {
      const b = byVertex.get(parseInt(g.id.substring(1)));
      if (!b) continue;
      const box = g.getBBox();
      const r = Math.max(7, Math.min(11, box.height * 0.28));
      const btn = document.createElementNS(svgNS, 'g');
      btn.setAttribute('class', b.w && b.w.length ? 'tlBtn tlAfter' : 'tlBtn');
      btn.dataset.v = b.v;
      const c = document.createElementNS(svgNS, 'circle');
      c.setAttribute('cx', box.x + box.width - r * 0.6);
      c.setAttribute('cy', box.y + r * 0.6);
      c.setAttribute('r', r);
      const t = document.createElementNS(svgNS, 'text');
      t.setAttribute('x', box.x + box.width - r * 0.6);
      t.setAttribute('y', box.y + r * 0.6 + r * 0.45);
      t.setAttribute('text-anchor', 'middle');
      t.setAttribute('font-size', r * 1.4);
      t.textContent = '⇧';
      const title = document.createElementNS(svgNS, 'title');
      title.textContent = 'Advance: ' + b.title;
      btn.append(title, c, t);
      btn.addEventListener('mouseenter', () => tlHover(b, true));
      btn.addEventListener('mouseleave', () => tlHover(b, false));
      g.parentNode.append(btn);
    }
  }

  function tlHover(b, on) {
    for (const [list, cls] of [[b.r, 'tlRemoved'], [b.nb, 'tlNb'], [b.w || [], 'tlFirst']])
      for (const v of list) {
        const g = document.getElementById('v' + v);
        if (g) g.classList.toggle(cls, on);
      }
  }

  // Shows a timeline response. anchor {x, y}: the screen point where the first new vertex (or anchor.id) should be.
  function tlShow(res, anchor, reset) {
    tl.session = res.session;
    const cur = filesState && filesState.loaded.find(f => f.id === filesState.current);
    if (cur) tl.resume = { path: cur.path, session: res.session }; // shown again after a visit to Pictures
    if (reset) scale = 1;
    let a = null;
    if (anchor) {
      const id = res.created && res.created.length ? 'v' + res.created[0] : anchor.id;
      if (id) a = { id, x: anchor.x, y: anchor.y };
    }
    history.length = 0;
    show(res, a);
    if (reset && baseSize) {
      // A new picture starts fitted to the view, but not smaller than a third of its natural size.
      scale = Math.max(0.35, Math.min(1, view.clientWidth / baseSize.w, view.clientHeight / baseSize.h));
      applyScale();
      view.scrollLeft = 0; view.scrollTop = 0;
    }
    tlBar(res);
    tl.refLoading = loadReference(!reset);
  }

  async function tlStart() {
    const res = await post('/api/tl/start', Object.assign(common(), {
      part: $('tlPart').value || 0, query: $('query').value, radius: $('radius').value
    }));
    if (!res.ok) { setStatus(res.message, true); return; }
    if (res.query) $('query').value = res.query; // the windows as drawn (narrowed to the vertex limit)
    tlShow(res, null, true);
    // A reference window in the query: show it in the reference panel once that is loaded.
    const m = $('query').value.trim().split(/\s+/).map(t => /^(.+):(\d+)-(\d+)$/.exec(t)).find(m => m);
    if (m) {
      await tl.refLoading;
      const ci = ref.contigs.findIndex(c => c.name === m[1]);
      if (ci >= 0) {
        const lo = +m[2], hi = +m[3], w = refWidth();
        ref.bpp = Math.max(0.02, (hi - lo) * 1.2 / w);
        ref.offset = (lo + hi) / 2 - w * ref.bpp / 2;
        refClamp();
        refView.scrollTop = Math.max(0, ref.layout[ci].top - 4);
        refRender();
      }
    }
  }

  async function tlStep(action, params, anchor) {
    if (!tl.session) return;
    const res = await post('/api/tl/' + action, Object.assign({ session: tl.session, engine: $('engine').value }, params || {}));
    if (!res.ok) { setStatus(res.message, true); return; }
    tlShow(res, anchor, false);
  }

  function screenCentre(g) {
    const r = g.getBoundingClientRect();
    return { x: r.left + r.width / 2, y: r.top + r.height / 2 };
  }

  $('tlUndo').onclick = () => tlStep('undo');
  $('tlAll').onclick = () => tlStep('advance_all', { max: 2000 });
  $('tlNext').onclick = () => tlStep('next');

  // Places of interest marked in the dot file (node attribute "places", titles from graph attributes "place_<id>").
  async function openPlace(place, item) {
    const res = await post('/api/query', Object.assign(common(), { mode: 'place', query: place.id }));
    if (!res.ok) { setStatus(res.message, true); return; }
    res.origLabel = place.title;
    res.foldLong = state ? state.foldLong : undefined;
    for (const el of document.querySelectorAll('#places .place')) el.classList.remove('active');
    item.classList.add('active');
    push(res, [], null, true);
  }

  async function loadPlaces() {
    const panel = $('places');
    panel.innerHTML = '';
    let res;
    try { res = await (await fetch('/api/places')).json(); } catch (e) { return; }
    if (!res.ok || !res.places.length) return;
    const h = document.createElement('h3');
    h.textContent = res.places.length + ' places of interest';
    panel.append(h);
    for (const p of res.places) {
      const item = document.createElement('div');
      item.className = 'place';
      item.innerHTML = '<span></span> <small></small>';
      item.firstChild.textContent = p.title;
      item.lastChild.textContent = '(' + p.size + ' vertices)';
      item.title = p.id;
      item.onclick = () => openPlace(p, item);
      panel.append(item);
    }
  }

  // Files: the loaded ones (click to switch; a file changed on disk can be reloaded) and the dot files under the
  // server's browse directories (click to load), plus any path typed in. Changes on disk (and new files) show up when
  // the Check button is pressed.
  let filesKey = '';
  let filesState = null; // the last /api/files answer
  function el(tag, cls, text) {
    const e = document.createElement(tag);
    if (cls) e.className = cls;
    if (text !== undefined) e.textContent = text;
    return e;
  }

  // The Timeline side's list of operation logs (loaded ones with their size, others open on click; indexing a big
  // log takes minutes).
  function renderLogs(res, isLog) {
    const panel = $('tlLogs');
    panel.innerHTML = '';
    // Paths may be given relative or absolute: the same file if one ends with the other.
    const same = (a, b) => a === b || a.endsWith('/' + b.replace(/^\.\//, '')) || b.endsWith('/' + a.replace(/^\.\//, ''));
    const loadedLogs = res.loaded.filter(f => f.timeline);
    const covered = p => loadedLogs.some(f => (f.logs || [f.path]).some(q => same(p, q)));
    const logs = loadedLogs.map(f => ({ path: f.path, stages: f.logs || [f.path], loaded: f }));
    for (const f of res.available)
      if (isLog(f.path) && !covered(f.path)) logs.push({ path: f.path, stages: [f.path], loaded: null });
    // "<run>/<NN_stage>/operation_log": the run (two directories) and the stages.
    const stageOf = p => p.replace(/\/operation_log\/?$/, '').split('/').pop();
    const runOf = p => p.replace(/\/operation_log\/?$/, '').split('/').slice(-3, -1).join('/');
    panel.append(el('h3', '', logs.length === 1 ? 'Operation log' : 'Operation logs (' + logs.length + ')'));
    if (!logs.length) {
      panel.append(el('p', '', 'No operation log found: run LJA with --operation-log true, or open one by path in Pictures.'));
      return;
    }
    for (const l of logs) {
      const f = l.loaded;
      const item = el('div', 'log' + (f && f.id === res.current ? ' active' : ''));
      item.append(el('span', '', runOf(l.path)), el('br'), el('small', '', l.stages.map(stageOf).join(' → ')));
      item.title = l.stages.join('\n');
      if (f) {
        item.append(el('br'), el('small', '', f.nodes.toLocaleString('en-US') + ' vertices in the history'));
        item.onclick = () => { if (f.id !== res.current) switchTo('/api/select', { id: f.id }); };
      } else {
        item.append(el('br'), el('small', '', 'not loaded: click to index it (can take minutes)'));
        item.onclick = () => switchTo('/api/open', { path: l.path });
      }
      panel.append(item);
    }
  }

  // Which side panel is shown: 'timeline' or 'pictures'. Opening a file switches to its side; the tabs switch the
  // side and, if another file of that side is loaded, select it (the last picture used, or the log).
  let sideMode = 'pictures';
  let lastPictureId = null;
  function setSideMode(mode) {
    sideMode = mode;
    document.body.classList.toggle('sidePic', mode === 'pictures');
    $('modeTl').classList.toggle('on', mode === 'timeline');
    $('modePic').classList.toggle('on', mode === 'pictures');
  }
  $('modeTl').onclick = () => {
    setSideMode('timeline');
    const cur = filesState && filesState.loaded.find(f => f.id === filesState.current);
    const log = filesState && filesState.loaded.find(f => f.timeline);
    if (log && !(cur && cur.timeline)) switchTo('/api/select', { id: log.id });
  };
  $('modePic').onclick = () => {
    setSideMode('pictures');
    const cur = filesState && filesState.loaded.find(f => f.id === filesState.current);
    if (cur && !cur.timeline) return;
    const pic = filesState && (filesState.loaded.find(f => f.id === lastPictureId && !f.timeline) ||
                               filesState.loaded.find(f => !f.timeline));
    if (pic) switchTo('/api/select', { id: pic.id });
    else setStatus('Choose a picture (dot file) on the left.', false);
  };

  function renderFiles(res) {
    filesState = res;
    const cur = res.loaded.find(f => f.id === res.current);
    if (cur && !cur.timeline) lastPictureId = cur.id;
    const key = JSON.stringify(res);
    if (key === filesKey) return;
    filesKey = key;
    const isLog = p => /(^|\/)operation_log$/.test(p) || res.loaded.some(f => f.timeline && f.path === p);
    renderLogs(res, isLog);
    const anyLog = res.loaded.some(f => f.timeline) || res.available.some(f => isLog(f.path));
    $('modeTl').disabled = !anyLog;
    $('modeTl').title = anyLog ? 'Operation logs: pictures that can be moved forward along the run'
                               : 'No operation log found (run LJA with --operation-log true)';
    const panel = $('files');
    panel.innerHTML = '';
    const head = el('h3', '', 'Pictures ');
    const check = el('button', '', 'Check for changes');
    check.title = 'Look for loaded files changed on disk and for new files to open';
    check.style.cssText = 'padding:1px 6px;font-size:12px;margin-left:6px';
    check.onclick = async () => {
      const r = await refreshFiles();
      if (r && r.ok) {
        const changed = r.loaded.filter(f => f.changed).length;
        setStatus(changed ? changed + ' loaded file(s) changed on disk: reload them in the Files panel.' :
                  'No loaded file changed on disk.', false);
      }
    };
    head.append(check);
    panel.append(head);
    // One tree of the browse directories' dot files (folders collapsible, their state kept in localStorage); loaded
    // files are marked, the current one highlighted with its folders opened and scrolled into view. Loaded files from
    // elsewhere (a typed path) form the folder "Other loaded files".
    const loadedByPath = new Map(res.loaded.map(f => [f.path, f]));
    const multiDir = res.dirs.length > 1;
    const entries = res.available.filter(f => !isLog(f.path)).map(f => {
      const dir = res.dirs.find(d => f.path.startsWith(d + '/'));
      const parts = f.name.split('/');
      if (multiDir && dir) parts.unshift(dir);
      return { path: f.path, parts, loaded: loadedByPath.get(f.path) };
    });
    const inTree = new Set(entries.map(e => e.path));
    for (const f of res.loaded)
      if (!f.timeline && !inTree.has(f.path)) entries.push({ path: f.path, parts: ['Other loaded files', f.name], loaded: f });
    let openState = {};
    try { openState = JSON.parse(localStorage.getItem('dotViewerFolders') || '{}'); } catch (e) {}
    const saveOpen = () => { try { localStorage.setItem('dotViewerFolders', JSON.stringify(openState)); } catch (e) {} };
    const root = { dirs: new Map(), files: [] };
    for (const e of entries) {
      let node = root;
      for (const p of e.parts.slice(0, -1)) {
        if (!node.dirs.has(p)) node.dirs.set(p, { dirs: new Map(), files: [] });
        node = node.dirs.get(p);
      }
      node.files.push(e);
    }
    let activeItem = null;
    const fileItem = e => {
      const f = e.loaded;
      const item = el('div', 'file' + (f ? ' loaded' : '') + (f && f.id === res.current ? ' active' : ''));
      item.append(el('span', '', e.parts[e.parts.length - 1]));
      item.title = e.path;
      if (f) {
        item.append(' ', el('small', '', '(' + f.nodes + ' vertices)'));
        if (f.changed) {
          item.append(' ', el('span', 'changed', 'changed on disk'));
          const b = el('button', '', 'Reload');
          b.onclick = ev => { ev.stopPropagation(); switchTo('/api/reload', { id: f.id }); };
          item.append(b);
        }
        if (f.id === res.current) activeItem = item;
        item.onclick = () => { if (f.id !== res.current) switchTo('/api/select', { id: f.id }); };
      } else {
        item.onclick = () => switchTo('/api/open', { path: e.path });
      }
      return item;
    };
    const countFiles = node => node.files.length + [...node.dirs.values()].reduce((s, d) => s + countFiles(d), 0);
    const hasActive = node => node.files.some(e => e.loaded && e.loaded.id === res.current) ||
                              [...node.dirs.values()].some(hasActive);
    const build = (node, container, prefix) => {
      for (const [name, sub] of node.dirs) {
        const key = prefix + '/' + name;
        const det = el('details');
        const active = hasActive(sub);
        det.open = active || !!openState[key];
        const sum = el('summary', active ? 'hasActive' : '');
        sum.append(name + ' ', el('small', '', '(' + countFiles(sub) + ')'));
        det.append(sum);
        det.addEventListener('toggle', () => { openState[key] = det.open; saveOpen(); });
        build(sub, det, key);
        container.append(det);
      }
      for (const e of node.files) container.append(fileItem(e));
    };
    if (!entries.length) panel.append(el('div', 'file', 'No dot files found: open one by path below'));
    build(root, panel, '');
    if (activeItem) requestAnimationFrame(() => activeItem.scrollIntoView({ block: 'nearest' }));
    const open = el('div', 'open');
    const input = el('input');
    input.placeholder = 'path to a dot file';
    const b = el('button', '', 'Open');
    const go = () => { if (input.value.trim()) switchTo('/api/open', { path: input.value.trim() }); };
    b.onclick = go;
    input.addEventListener('keydown', e => { if (e.key === 'Enter') go(); });
    open.append(input, b);
    panel.append(open);
  }

  async function refreshFiles() {
    let res;
    try { res = await (await fetch('/api/files')).json(); } catch (e) { return null; }
    if (res.ok) renderFiles(res);
    return res;
  }

  // Opens, selects or reloads a file; the views, history and places then belong to the new current file.
  async function switchTo(url, params) {
    $('busy').style.display = 'block';
    const res = await post(url, params);
    if (!res.ok) { setStatus(res.message, true); return; }
    renderFiles(res);
    history.length = 0;
    state = null;
    $('longThr').value = '';
    view.innerHTML = '';
    await openCurrent(res);
  }

  // A dot file's start: a file with at most `limit` vertices is drawn whole without folding, a huge one waits for a
  // query (or the Folded graph button), the others show their folded graph.
  async function openStart() {
    let info = null;
    try { info = await (await fetch('/api/info', { method: 'POST' })).json(); } catch (e) { info = null; }
    if (info && info.nodes !== undefined) {
      if (info.nodes <= (parseInt($('limit').value, 10) || 300)) {
        const res = await post('/api/query', Object.assign(common(), { mode: 'all' }));
        if (res.ok) { push(res, [], null, true); return; }
      }
      if (info.auto_fold_max !== undefined && info.nodes > info.auto_fold_max) {
        setStatus('A large graph: ' + info.nodes + ' vertices, ' + info.edges + ' edges. Enter vertex ids, labels ' +
                  'or tooltips and Draw; "Folded graph" folds the whole graph (can take minutes).', false);
        return;
      }
    }
    openTop();
  }

  // The current file's start: an operation log waits for a query, a dot file is opened by openStart.
  async function openCurrent(files) {
    const cur = files.loaded.find(f => f.id === files.current);
    tlEnter(!!(cur && cur.timeline));
    setSideMode(cur && cur.timeline ? 'timeline' : 'pictures');
    await loadPlaces();
    await loadReference();
    if (tl.on) {
      refView.innerHTML = '';
      await tlLoadInfo();
      // Back from Pictures: the log's last picture, if the server still keeps its session.
      if (tl.resume && cur && tl.resume.path === cur.path) {
        const res = await post('/api/tl/view', { session: tl.resume.session, engine: $('engine').value });
        if (res.ok) {
          if (res.query) $('query').value = res.query;
          tlShow(res, null, true);
        }
      }
    } else {
      await openStart();
    }
  }

  $('draw').onclick = draw;
  $('top').onclick = openTop;
  $('longThr').addEventListener('keydown', e => { if (e.key === 'Enter') { e.preventDefault(); openTop(); } });
  $('hideIsolated').onchange = () => { if (state && state.kind === 'fold' && state.view === 'top') openFold('top', [], null, state.foldLong); };
  $('query').addEventListener('keydown', e => {
    if (e.key === 'Enter' && !e.shiftKey) { e.preventDefault(); draw(); }
  });
  $('back').onclick = () => { if (history.length) show(history.pop(), null); };

  function zoomAt(factor, cx, cy) {
    const rect = view.getBoundingClientRect();
    const px = (cx === undefined ? rect.width / 2 : cx - rect.left);
    const py = (cy === undefined ? rect.height / 2 : cy - rect.top);
    const x = view.scrollLeft + px, y = view.scrollTop + py;
    scale = Math.min(20, Math.max(0.01, scale * factor));
    const old = { w: view.scrollWidth, h: view.scrollHeight };
    applyScale();
    view.scrollLeft = x * view.scrollWidth / old.w - px;
    view.scrollTop = y * view.scrollHeight / old.h - py;
  }
  $('zoomIn').onclick = () => zoomAt(1.25);
  $('zoomOut').onclick = () => zoomAt(0.8);
  $('fit').onclick = () => {
    if (!baseSize) return;
    scale = Math.min(view.clientWidth / baseSize.w, view.clientHeight / baseSize.h);
    applyScale();
  };
  view.addEventListener('wheel', e => {
    if (!e.ctrlKey) return;
    e.preventDefault();
    zoomAt(e.deltaY < 0 ? 1.15 : 1 / 1.15, e.clientX, e.clientY);
  }, { passive: false });

  // Drag to pan; a press without movement counts as a click.
  let drag = null;
  view.addEventListener('mousedown', e => {
    if (e.button !== 0) return;
    drag = { x: e.clientX, y: e.clientY, sl: view.scrollLeft, st: view.scrollTop, moved: false };
  });
  window.addEventListener('mousemove', e => {
    if (!drag) return;
    const dx = e.clientX - drag.x, dy = e.clientY - drag.y;
    if (Math.abs(dx) + Math.abs(dy) > 4) { drag.moved = true; view.classList.add('dragging'); }
    if (drag.moved) { view.scrollLeft = drag.sl - dx; view.scrollTop = drag.st - dy; }
  });
  window.addEventListener('mouseup', () => { view.classList.remove('dragging'); });
  view.addEventListener('click', e => {
    const moved = drag && drag.moved;
    drag = null;
    if (moved || !state) return;
    const btn = e.target.closest('.tlBtn');
    if (btn && state.kind === 'timeline') {
      e.preventDefault();
      const b = state.buttons.find(b => b.v === parseInt(btn.dataset.v));
      const g = b ? document.getElementById('v' + b.v) : null;
      if (b) tlStep('advance', { event: b.e }, g ? screenCentre(g) : null);
      return;
    }
    const g = e.target.closest('g.node');
    if (!g) return;
    const kind = g.id.charAt(0), idx = parseInt(g.id.substring(1));
    if (g.classList.contains('pickable')) {
      e.preventDefault();
      pickVertex(idx, true);
      return;
    }
    if (!g.classList.contains('clickable')) return;
    e.preventDefault();
    if (kind === 'p') {
      openFold('P' + idx, state.trail || [], null, state.foldLong);
    } else if (kind === 'c') {
      openComponent(idx);
    } else if (kind === 'v' && state.kind === 'fold') {
      openOriginal(idx).then(() => pickVertex(idx, true));
    } else if (kind === 'v') {
      const r = g.getBoundingClientRect();
      expand(idx, { id: g.id, x: r.left + r.width / 2, y: r.top + r.height / 2 });
    }
  });

  // ---------------------------------------------------------------------------------------------------------------
  // Reference panel: the reference sequences of the file (from the alignment tooltips) as horizontal tracks with the
  // stretches spelled by each vertex. It has its own pan and zoom: offset = position at the left edge, bpp = bases
  // per pixel. Marks of vertices drawn in the graph picture are blue, the others grey; marks of the picked vertex are
  // orange, with an orange stripe through all lanes of the sequence. BED intervals under a "track name=..." line
  // (e.g. hifiasm contigs) are drawn as lanes of arrows between the band and the marks.
  // Marks are arrows labelled with the vertex name without its "-": pointing right if the reference reads that vertex,
  // left if it reads its reverse complement ("-name"). Annotated intervals (BED files next to the dot, e.g. rDNA) are
  // drawn as a band under the ruler and faintly across the lanes; they may extend beyond the sequence.
  const refView = $('refView');
  const ref = {
    contigs: [], marks: [], ann: [], byNode: new Map(), names: new Map(), minPos: 0, maxLen: 0,
    offset: 0, bpp: 1, layout: [], height: 0,
    picked: null, pickedTwin: null,   // dot indices of the picked vertex and its reverse complement
  };
  // Per sequence: a title line, a ruler, the annotation band (if any), then the lanes of marks.
  const REF_HEAD = 34, REF_ANN = 16, REF_LANE = 16, REF_GAP = 10, REF_MARGIN = 6, REF_TRACK_HEAD = 13;

  function fmtPos(x) { return Math.round(x).toLocaleString('en-US'); }
  function fmtBp(x, step) {
    if (step >= 1e6 || (x >= 1e6 && step >= 1e5)) return (x / 1e6).toFixed(step >= 1e6 ? 0 : 1) + ' Mb';
    if (x >= 1e6) return (x / 1e6).toFixed(step >= 1e4 ? 2 : 3) + ' Mb';
    if (step >= 1e3 || x >= 1e4) return (x / 1e3).toFixed(step >= 1e3 ? 0 : 1) + ' kb';
    return Math.round(x) + '';
  }
  function niceStep(raw) {
    const p = Math.pow(10, Math.floor(Math.log10(Math.max(raw, 1e-9))));
    for (const m of [1, 2, 5, 10]) if (m * p >= raw) return Math.max(1, m * p);
    return 10 * p;
  }
  function longThreshold() {
    const v = parseFloat(state && state.foldLong !== undefined ? state.foldLong : $('longThr').value);
    return isFinite(v) && v > 0 ? v : 50000;
  }
  function markName(m) { return ref.names.get(m.v) || ('#' + m.v); }
  // Tooltip lines of a mark beyond its reference interval: where it lies in the vertex (whole or partial), and for a
  // stretch joined from several alignment pieces, each piece in both coordinates and each difference between them.
  function markDetails(m, name) {
    const partial = m.len > 0 && (m.vx > 1 || m.vy + 1 < m.len);
    let res = '\nin ' + name + ': ' + fmtPos(m.vx) + '-' + fmtPos(m.vy) + (m.len ? ' of ' + fmtPos(m.len) : '') +
              (partial ? ' (partial alignment)' : ' (whole vertex)');
    if (m.pieces.length > 1) {
      res += '\njoined from ' + m.pieces.length + ' alignments (reference ↔ vertex):';
      m.pieces.forEach((p, k) => {
        if (k > 0) {
          const q = m.pieces[k - 1];
          const rg = p[0] - q[1], vg = p[2] - q[3];
          const side = g => g > 0 ? fmtPos(g) + ' bp' : g < 0 ? fmtPos(-g) + ' bp overlap' : 'none';
          if (Math.abs(rg) > 1 || Math.abs(vg) > 1)
            res += '\n   difference: reference ' + side(rg) + ', vertex ' + side(vg) +
                   (rg - vg > 0 ? ' → reference has ' + fmtPos(rg - vg) + ' bp more' :
                    rg - vg < 0 ? ' → vertex has ' + fmtPos(vg - rg) + ' bp more' : ' → substitution-like');
        }
        res += '\n   ' + fmtPos(p[0]) + '-' + fmtPos(p[1]) + ' ↔ ' + fmtPos(p[2]) + '-' + fmtPos(p[3]);
      });
    }
    return res;
  }
  // Label and direction of a mark: the vertex name without "-", and +1 if the reference reads the vertex as named
  // so, -1 if it reads its reverse complement.
  function markLabel(m) {
    const n = markName(m);
    return n.charAt(0) === '-' ? { label: n.substring(1), dir: -1 } : { label: n, dir: 1 };
  }

  // keepView: the same reference again with other vertices (a timeline step): keep the zoom, position and selection.
  async function loadReference(keepView) {
    const oldNames = ref.contigs.map(c => c.name).join('\n');
    let res = null;
    const url = tl.on ? '/api/reference?session=' + tl.session : '/api/reference';
    try { res = await (await fetch(url)).json(); } catch (e) { res = null; }
    ref.contigs = []; ref.marks = []; ref.ann = []; ref.tracked = []; ref.byNode = new Map(); ref.names = new Map();
    if (!keepView) ref.picked = ref.pickedTwin = null;
    if (res && res.ok) {
      ref.contigs = res.contigs;
      ref.names = new Map(res.names);
      ref.marks = res.marks.map(a => ({ c: a[0], s: a[1], e: a[2], v: a[3], t: a[4], len: a[5], vx: a[6], vy: a[7],
                                        pieces: a[8] || [], lane: 0 }));
      ref.marks.forEach((m, i) => {
        if (!ref.byNode.has(m.v)) ref.byNode.set(m.v, []);
        ref.byNode.get(m.v).push(i);
      });
      const all = (res.annotations || []).map(a => ({ c: a[0], s: a[1], e: a[2], name: a[3], color: a[4],
                                                       strand: a[5] || '.', track: a[6] || '', lane: 0 }));
      ref.ann = all.filter(a => !a.track);
      ref.tracked = all.filter(a => a.track);
      ref.tracked.sort((a, b) => a.c - b.c || a.s - b.s || b.e - a.e);
    }
    const trackNames = [...new Set(ref.tracked.map(a => a.track))];
    // Lanes: within a contig, each mark goes to the first lane whose last mark ends before it starts.
    ref.layout = [];
    let y = REF_MARGIN;
    ref.maxLen = 0;
    ref.minPos = 0;
    ref.contigs.forEach((c, ci) => {
      const ends = [];
      for (const m of ref.marks) {
        if (m.c !== ci) continue;
        let lane = ends.findIndex(e => e <= m.s);
        if (lane < 0) { lane = ends.length; ends.push(0); }
        ends[lane] = m.e;
        m.lane = lane;
      }
      const lanes = Math.max(1, ends.length);
      const annotated = ref.ann.some(a => a.c === ci);
      // Named tracks (e.g. hifiasm contigs) get their own lanes between the band and the vertex marks. An interval goes
      // to a lane only if the lane's last interval ends at least 1% of the sequence before it starts: overlapping and
      // abutting contigs are drawn at different heights.
      let ty = y + REF_HEAD + (annotated ? REF_ANN : 0);
      const tracks = [];
      const trackPad = c.length * 0.01;
      for (const t of trackNames) {
        const tends = [];
        for (const a of ref.tracked) {
          if (a.c !== ci || a.track !== t) continue;
          let lane = tends.findIndex(e => e + trackPad <= a.s);
          if (lane < 0) { lane = tends.length; tends.push(0); }
          tends[lane] = a.e;
          a.lane = lane;
        }
        if (!tends.length) continue;
        tracks.push({ name: t, top: ty + REF_TRACK_HEAD, lanes: tends.length });
        ty += REF_TRACK_HEAD + tends.length * REF_LANE;
      }
      const marksTop = ty + (tracks.length ? REF_TRACK_HEAD : 0);
      ref.layout.push({ top: y, lanes, annotated, tracks, marksTop, bottom: marksTop + lanes * REF_LANE });
      y = marksTop + lanes * REF_LANE + REF_GAP;
      ref.maxLen = Math.max(ref.maxLen, c.length);
    });
    for (const a of ref.ann.concat(ref.tracked)) {
      ref.minPos = Math.min(ref.minPos, a.s);
      ref.maxLen = Math.max(ref.maxLen, a.e);
    }
    ref.height = y;
    const n = ref.contigs.length;
    $('refInfo').textContent = n ? n + ' sequence' + (n > 1 ? 's' : '') + ', ' + ref.marks.length + ' vertex stretches' +
                                   (ref.ann.length ? ', ' + ref.ann.length + ' annotated intervals' : '') +
                                   trackNames.map(t => ', ' + ref.tracked.filter(a => a.track === t).length + ' ' + t).join('') +
                                   (document.body.classList.contains('timeline')
                                        ? ' · blue: vertex in the picture, grey: final graph (contigs), orange: selected'
                                        : ' · blue: vertex in the picture, orange: selected') +
                                   ' · ▶ reference reads the vertex, ◀ its reverse complement'
                                 : 'no reference alignments in this file (vertex/edge tooltips "contig[a:b]->vertex[x,y]")';
    if (keepView && n && ref.contigs.map(c => c.name).join('\n') === oldNames) { refClamp(); refRender(); }
    else refFit();
  }

  function refWidth() { return Math.max(100, refView.clientWidth); }

  function refClamp() {
    const span = refWidth() * ref.bpp;
    ref.offset = Math.min(Math.max(ref.offset, ref.minPos - span / 2), Math.max(ref.minPos, ref.maxLen - span / 2));
  }

  function refFit() {
    const w = refWidth();
    const total = ref.maxLen - ref.minPos;
    ref.bpp = total > 0 ? total / Math.max(50, w - 40) : 1;
    ref.offset = ref.minPos - 20 * ref.bpp;
    refRender();
  }

  function refZoomAt(factor, px) {
    const w = refWidth();
    if (px === undefined) px = w / 2;
    const pos = ref.offset + px * ref.bpp;
    const maxBpp = Math.max(1, (ref.maxLen - ref.minPos) / 50);
    ref.bpp = Math.min(maxBpp, Math.max(0.02, ref.bpp / factor));
    ref.offset = pos - px * ref.bpp;
    refClamp();
    refRender();
  }

  // Dot indices of the vertices drawn in the graph picture.
  function drawnVertices() {
    const res = new Set();
    for (const g of view.querySelectorAll('g.node')) if (g.id.charAt(0) === 'v') res.add(parseInt(g.id.substring(1)));
    return res;
  }

  function refRender() {
    const w = refWidth();
    if (!ref.contigs.length) { refView.innerHTML = ''; return; }
    const drawn = drawnVertices();
    const longThr = longThreshold();
    const x = p => (p - ref.offset) / ref.bpp;
    const left = ref.offset, right = ref.offset + w * ref.bpp;
    const step = niceStep(ref.bpp * 110);
    const parts = [];
    parts.push('<svg xmlns="http://www.w3.org/2000/svg" width="' + w + '" height="' + ref.height + '" font-family="system-ui, sans-serif" font-size="11">');
    ref.contigs.forEach((c, ci) => {
      const lay = ref.layout[ci];
      const x0 = Math.max(0, x(0)), x1 = Math.min(w, x(c.length));
      const base = lay.top + REF_HEAD - 4;
      if (x1 > x0) parts.push('<line x1="' + x0 + '" x2="' + x1 + '" y1="' + base + '" y2="' + base + '" stroke="#888" stroke-width="2"/>');
      for (let t = Math.max(0, Math.ceil(left / step) * step); t <= Math.min(c.length, right); t += step) {
        const tx = x(t);
        parts.push('<line x1="' + tx + '" x2="' + tx + '" y1="' + (base - 4) + '" y2="' + base + '" stroke="#888"/>');
        if (t > 0) parts.push('<text x="' + (tx + 2) + '" y="' + (base - 5) + '" fill="#777">' + fmtBp(t, step) + '</text>');
      }
      const title = c.name + ' (' + fmtPos(c.length) + (c.exact ? '' : '+') + ')';
      parts.push('<text x="4" y="' + (lay.top + 10) + '" font-weight="600" fill="#333">' + esc(title) + '</text>');
    });
    // Annotations: a band under the ruler and a faint shade across the lanes; at least 3 px wide, so that an assembly
    // gap (one base after compression) stays visible.
    for (const a of ref.ann) {
      if (a.e < left || a.s > right) continue;
      const lay = ref.layout[a.c];
      const c = ref.contigs[a.c];
      let x0 = Math.max(-2, x(a.s)), x1 = Math.min(w + 2, x(a.e));
      if (x1 - x0 < 3) { const mid = (x0 + x1) / 2; x0 = mid - 1.5; x1 = mid + 1.5; }
      const color = /^\d+,\d+,\d+$/.test(a.color) ? 'rgb(' + a.color + ')' : '#555';
      const where = a.e <= 0 ? ' (before the sequence)' : a.s >= c.length ? ' (after the sequence)' :
                    a.s < 0 || a.e > c.length ? ' (partly outside the sequence)' : '';
      const tip = a.name + '\n' + c.name + ': ' + fmtPos(a.s) + '-' + fmtPos(a.e) + ' (' + fmtPos(a.e - a.s) + ' bp)' + where;
      parts.push('<rect x="' + x0 + '" y="' + lay.marksTop + '" width="' + (x1 - x0) + '" height="' + (lay.bottom - lay.marksTop) +
                 '" fill="' + color + '" fill-opacity="0.12" pointer-events="none"/>');
      parts.push('<rect x="' + x0 + '" y="' + (lay.top + REF_HEAD) + '" width="' + (x1 - x0) + '" height="' + (REF_ANN - 4) +
                 '" fill="' + color + '"><title>' + esc(tip) + '</title></rect>');
      const label = a.name.replace(/ \(.*/, '');
      if (x1 - x0 > label.length * 6.2 + 6) {
        const tx = Math.max(x0, 0) + (Math.min(x1, w) - Math.max(x0, 0)) / 2;
        parts.push('<text x="' + tx + '" y="' + (lay.top + REF_HEAD + REF_ANN - 7) + '" text-anchor="middle" font-size="10" pointer-events="none" fill="#fff">' + esc(label) + '</text>');
      }
    }
    // An arrow: a box with a pointed end in the reading direction (dir 0: plain box).
    const arrow = (x0, x1, top, bot, dir) => {
      const midY = (top + bot) / 2, head = Math.min(6, Math.max(1, x1 - x0) / 2);
      const pts = dir > 0 ? [[x0, top], [x1 - head, top], [x1, midY], [x1 - head, bot], [x0, bot]]
                : dir < 0 ? [[x1, top], [x0 + head, top], [x0, midY], [x0 + head, bot], [x1, bot]]
                : [[x0, top], [x1, top], [x1, bot], [x0, bot]];
      return pts.map(p => p[0].toFixed(1) + ',' + p[1]).join(' ');
    };
    // Named tracks: a title row, then lanes of arrows (direction = strand), shades alternating by lane position.
    ref.layout.forEach((lay, ci) => {
      for (const t of lay.tracks) parts.push('<text x="4" y="' + (t.top - 3) + '" font-size="10" fill="#6a4c93">' + esc(t.name) + '</text>');
    });
    ref.tracked.forEach((a, i) => {
      if (a.e < left || a.s > right) return;
      const lay = ref.layout[a.c];
      const t = lay.tracks.find(t => t.name === a.track);
      const x0 = Math.max(-12, x(a.s)), x1 = Math.min(w + 12, x(a.e));
      const y = t.top + a.lane * REF_LANE;
      const dir = a.strand === '+' ? 1 : a.strand === '-' ? -1 : 0;
      const color = /^\d+,\d+,\d+$/.test(a.color) ? 'rgb(' + a.color + ')' : (i % 2 ? '#9b7fc4' : '#7b5ea7');
      const label = a.name.replace(/ .*/, '');
      const tip = (dir > 0 ? '▶ ' : dir < 0 ? '◀ ' : '') + a.track + ': ' + a.name + '\n' + ref.contigs[a.c].name + ': ' +
                  fmtPos(a.s) + '-' + fmtPos(a.e) + ' (' + fmtPos(a.e - a.s) + ' bp)';
      // A dark outline marks where each contig starts and ends.
      parts.push('<polygon points="' + arrow(x0, x1, y + 1, y + REF_LANE - 2, dir) + '" fill="' + color +
                 '" stroke="#2b1d3d" stroke-width="1"><title>' + esc(tip) + '</title></polygon>');
      if (x1 - x0 > label.length * 6.2 + 14) {
        const tx = Math.max(x0, 0) + (Math.min(x1, w) - Math.max(x0, 0)) / 2;
        parts.push('<text x="' + tx + '" y="' + (y + REF_LANE - 5) + '" text-anchor="middle" pointer-events="none" fill="#fff">' + esc(label) + '</text>');
      }
    });
    // The selected vertex: an orange stripe through all lanes of its sequence, so it can be compared with the tracks.
    if (ref.picked !== null) {
      for (const m of ref.marks) {
        if ((m.v !== ref.picked && m.v !== ref.pickedTwin) || m.e < left || m.s > right) continue;
        const lay = ref.layout[m.c];
        let x0 = x(m.s), x1 = x(m.e);
        if (x1 - x0 < 3) { const mid = (x0 + x1) / 2; x0 = mid - 1.5; x1 = mid + 1.5; }
        parts.push('<rect x="' + x0 + '" y="' + (lay.top + REF_HEAD) + '" width="' + (x1 - x0) + '" height="' +
                   (lay.bottom - lay.top - REF_HEAD) + '" fill="#e65100" fill-opacity="0.15" stroke="#e65100" stroke-opacity="0.5" pointer-events="none"/>');
      }
    }
    ref.marks.forEach((m, i) => {
      if (m.e < left || m.s > right) return;
      const lay = ref.layout[m.c];
      let x0 = x(m.s), x1 = x(m.e);
      x0 = Math.max(-12, x0); x1 = Math.min(w + 12, x1);
      const wd = Math.max(1, x1 - x0);
      const y = lay.marksTop + m.lane * REF_LANE;
      const picked = ref.picked !== null && (m.v === ref.picked || m.v === ref.pickedTwin);
      const isLong = m.len >= longThr;
      const inPicture = drawn.has(m.v) || (m.t >= 0 && drawn.has(m.t));
      const fill = picked ? '#e65100' : inPicture ? (isLong ? '#1f4e79' : '#2e75b6') : (isLong ? '#b4bcc6' : '#dde2e8');
      const name = markName(m);
      const { label, dir } = markLabel(m);
      const tip = (dir > 0 ? '▶ ' : '◀ ') + label + (m.len ? ' (' + fmtPos(m.len) + ' bp)' : '') + '\nthe reference reads ' + name +
                  (dir > 0 ? ' (the vertex as named)' : ' (the reverse complement of ' + label + ')') + '\n' + ref.contigs[m.c].name + ': ' +
                  fmtPos(m.s) + '-' + fmtPos(m.e) + ' (' + fmtPos(m.e - m.s) + ' bp)' + markDetails(m, name) +
                  (inPicture ? '\nin the picture: click to go to it' : '\nnot in the picture: click to add it');
      // Arrow: a box with a pointed end in the reading direction.
      const top = y + 1, bot = y + REF_LANE - 2, midY = (top + bot) / 2;
      const head = Math.min(6, wd / 2);
      const pts = dir > 0
        ? [[x0, top], [x1 - head, top], [x1, midY], [x1 - head, bot], [x0, bot]]
        : [[x1, top], [x0 + head, top], [x0, midY], [x0 + head, bot], [x1, bot]];
      parts.push('<polygon class="mark" data-i="' + i + '" points="' + pts.map(p => p[0].toFixed(1) + ',' + p[1]).join(' ') +
                 '" fill="' + fill + '"' + (picked ? ' stroke="#000" stroke-width="1"' : '') + '><title>' + esc(tip) + '</title></polygon>');
      // Where joined pieces differ from the reference: a white notch from the top and the bottom.
      for (let k = 1; k < m.pieces.length; k++) {
        const q = m.pieces[k - 1], p = m.pieces[k];
        if (Math.abs(p[0] - q[1]) <= 1 && Math.abs(p[2] - q[3]) <= 1) continue;
        const nx = x((q[1] + p[0]) / 2);
        if (nx < x0 + 2 || nx > x1 - 2) continue;
        parts.push('<line x1="' + nx + '" x2="' + nx + '" y1="' + top + '" y2="' + (top + 4) + '" stroke="#fff" stroke-width="1.5" pointer-events="none"/>');
        parts.push('<line x1="' + nx + '" x2="' + nx + '" y1="' + (bot - 4) + '" y2="' + bot + '" stroke="#fff" stroke-width="1.5" pointer-events="none"/>');
      }
      if (wd > label.length * 6.2 + 14) {
        const tx = Math.max(x0, 0) + (Math.min(x1, w) - Math.max(x0, 0)) / 2;
        parts.push('<text x="' + tx + '" y="' + (y + REF_LANE - 5) + '" text-anchor="middle" pointer-events="none" fill="' +
                   (picked || inPicture ? '#fff' : '#123') + '">' + esc(label) + '</text>');
      }
    });
    parts.push('</svg>');
    refView.innerHTML = parts.join('');
  }

  function esc(s) { return String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;'); }

  // Shows the stretches of vertex idx (and of its reverse complement) in orange and scrolls the panel to them.
  function pickVertex(idx, scroll) {
    let twin = null;
    const own = ref.byNode.get(idx) || [];
    for (const i of own) if (ref.marks[i].t >= 0) twin = ref.marks[i].t;
    if (twin === null) {
      // The vertex itself has no marks: find its reverse complement by name among the vertices that have some.
      const name = ref.names.get(idx);
      for (const [v, n] of ref.names) if (name !== undefined && (n === '-' + name || '-' + n === name)) twin = v;
    }
    ref.picked = idx;
    ref.pickedTwin = twin;
    for (const g of view.querySelectorAll('g.node.picked')) g.classList.remove('picked');
    for (const id of [idx, twin]) {
      const g = id === null ? null : document.getElementById('v' + id);
      if (g) g.classList.add('picked');
    }
    const list = own.concat(twin !== null ? (ref.byNode.get(twin) || []) : []).map(i => ref.marks[i]);
    list.sort((a, b) => a.c - b.c || a.s - b.s);
    const g = document.getElementById('v' + idx);
    const title = g && g.querySelector('title') ? g.querySelector('title').textContent : (ref.names.get(idx) || '#' + idx);
    if (!list.length) {
      setStatus('Vertex ' + title + ' has no reference alignment.', false);
      refRender();
      return;
    }
    const shown = list.slice(0, 6).map(m => (markLabel(m).dir > 0 ? '▶ ' : '◀ ') + markName(m) + ' at ' +
                                            ref.contigs[m.c].name + ':' + fmtPos(m.s) + '-' + fmtPos(m.e));
    setStatus('Vertex ' + title + ': ' + list.length + ' reference stretch' + (list.length > 1 ? 'es' : '') + ': ' +
              shown.join('; ') + (list.length > 6 ? '; ...' : ''), false);
    if (scroll) {
      // Keep the zoom if the first contig's stretches fit; otherwise zoom out just enough, then centre them.
      const first = list.filter(m => m.c === list[0].c);
      const lo = Math.min(...first.map(m => m.s)), hi = Math.max(...first.map(m => m.e));
      const w = refWidth();
      if ((hi - lo) / ref.bpp > w * 0.9) ref.bpp = (hi - lo) / (w * 0.9);
      if (lo < ref.offset || hi > ref.offset + w * ref.bpp) ref.offset = (lo + hi) / 2 - w * ref.bpp / 2;
      refClamp();
      const lay = ref.layout[list[0].c];
      const top = lay.top, bottom = lay.bottom;
      if (top < refView.scrollTop || bottom > refView.scrollTop + refView.clientHeight) refView.scrollTop = Math.max(0, top - 4);
    }
    refRender();
  }

  function centerOn(g) {
    const r = g.getBoundingClientRect(), vr = view.getBoundingClientRect();
    view.scrollLeft += r.left + r.width / 2 - (vr.left + vr.width / 2);
    view.scrollTop += r.top + r.height / 2 - (vr.top + vr.height / 2);
    g.classList.add('pulse');
    setTimeout(() => g.classList.remove('pulse'), 1500);
  }

  // A stretch clicked: go to its vertex if the picture has it (or its reverse complement), else add the vertex to the
  // picture (in the original graph; from a folded view this opens the vertex with its neighbours).
  async function goToMark(m) {
    for (const id of [m.v, m.t]) {
      const g = id >= 0 ? document.getElementById('v' + id) : null;
      if (g) { pickVertex(id, false); centerOn(g); return; }
    }
    let res;
    if (state && state.kind === 'timeline') {
      await tlStep('add', { vertex: m.v });
    } else if (state && state.kind === 'orig') {
      res = await post('/api/add', Object.assign(common(), {
        nodes: state.nodes.join(','), highlight: state.highlight.join(','), vertex: m.v
      }));
      if (!res.ok) { setStatus(res.message, true); return; }
      res.origLabel = state.origLabel;
      res.foldLong = state.foldLong;
      push(res, state.trail, null, false);
    } else {
      res = await post('/api/query', Object.assign(common(), { mode: 'index', query: String(m.v) }));
      if (!res.ok) { setStatus(res.message, true); return; }
      res.foldLong = state ? state.foldLong : undefined;
      push(res, state ? (state.trail || []) : [], null, true);
    }
    pickVertex(m.v, false);
    const g = document.getElementById('v' + m.v);
    if (g) centerOn(g);
  }

  // Pan by dragging, zoom with ctrl+wheel, pan horizontally with shift+wheel or a horizontal wheel; a press without
  // movement on a stretch is a click.
  let refDrag = null;
  refView.addEventListener('mousedown', e => {
    if (e.button !== 0) return;
    refDrag = { x: e.clientX, y: e.clientY, off: ref.offset, st: refView.scrollTop, moved: false, target: e.target };
    e.preventDefault();
  });
  window.addEventListener('mousemove', e => {
    if (!refDrag) return;
    const dx = e.clientX - refDrag.x, dy = e.clientY - refDrag.y;
    if (Math.abs(dx) + Math.abs(dy) > 4) { refDrag.moved = true; refView.classList.add('dragging'); }
    if (refDrag.moved) {
      ref.offset = refDrag.off - dx * ref.bpp;
      refClamp();
      refView.scrollTop = refDrag.st - dy;
      refRender();
    }
  });
  window.addEventListener('mouseup', () => {
    if (!refDrag) return;
    const d = refDrag;
    refDrag = null;
    refView.classList.remove('dragging');
    if (d.moved) return;
    const r = d.target.closest ? d.target.closest('.mark') : null;
    if (r) goToMark(ref.marks[parseInt(r.getAttribute('data-i'))]);
  });
  refView.addEventListener('wheel', e => {
    const rect = refView.getBoundingClientRect();
    if (e.ctrlKey) {
      e.preventDefault();
      refZoomAt(e.deltaY < 0 ? 1.25 : 0.8, e.clientX - rect.left);
    } else if (e.shiftKey || Math.abs(e.deltaX) > Math.abs(e.deltaY)) {
      e.preventDefault();
      ref.offset += (e.shiftKey ? e.deltaY || e.deltaX : e.deltaX) * ref.bpp;
      refClamp();
      refRender();
    }
  }, { passive: false });
  $('refZoomIn').onclick = () => refZoomAt(1.5);
  $('refZoomOut').onclick = () => refZoomAt(1 / 1.5);
  $('refFit').onclick = refFit;
  $('refClear').onclick = () => {
    ref.picked = ref.pickedTwin = null;
    for (const g of view.querySelectorAll('g.node.picked')) g.classList.remove('picked');
    refRender();
  };
  window.addEventListener('resize', () => refRender());

  // Resizing the panel by dragging the bar above it.
  let resizeDrag = null;
  $('refResize').addEventListener('mousedown', e => {
    resizeDrag = { y: e.clientY, h: $('refPanel').offsetHeight };
    e.preventDefault();
  });
  window.addEventListener('mousemove', e => {
    if (!resizeDrag) return;
    const h = Math.min(window.innerHeight * 0.8, Math.max(40, resizeDrag.h - (e.clientY - resizeDrag.y)));
    $('refPanel').style.height = h + 'px';
  });
  window.addEventListener('mouseup', () => { if (resizeDrag) { resizeDrag = null; refRender(); } });

  function download(name, text, type) {
    const a = document.createElement('a');
    a.href = URL.createObjectURL(new Blob([text], { type }));
    a.download = name;
    a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 1000);
  }
  $('dlSvg').onclick = () => state && download('subgraph.svg', state.svg, 'image/svg+xml');
  $('dlDot').onclick = () => state && download('subgraph.dot', state.dot, 'text/vnd.graphviz');

  (async () => {
    const res = await refreshFiles();
    if (res && res.loaded.length) {
      openCurrent(res);
    } else {
      setSideMode(res && !$('modeTl').disabled ? 'timeline' : 'pictures');
      setStatus('No file loaded: choose one on the left.', false);
    }
  })();
})();
</script>
</body>
</html>
)PAGE";
}
