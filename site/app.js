'use strict';
const $ = id => document.getElementById(id);
const policies = ['confidence', 'diversity', 'random'];
const labels = {confidence: 'Confidence', diversity: 'Diversity', random: 'Fixed random'};
const svgNS = 'http://www.w3.org/2000/svg';
let data, system = 'P67701', replicate = 0, policy = 'diversity', active = null, timer = null;
const reduced = matchMedia('(prefers-reduced-motion: reduce)');
function cohort() {
  return data.cohorts.find(c => c.system === system && c.replicate === replicate && c.pool === $('pool').value && c.gate === $('gate').value);
}
function poolCandidates() {
  return data.candidates.filter(c => c.system === system && c.replicate === replicate && c.pool === $('pool').value);
}
function evaluation() { return cohort().evaluations.find(e => e.policy === policy); }
function diagnostics() {
  return data.diagnostics.find(c => c.system === system && c.replicate === replicate && c.pool === $('pool').value && c.gate === $('gate').value);
}
function stop() { clearInterval(timer); timer = null; $('turn').textContent = 'Rotate view'; }
function noteKey() { return `conformation-review:${system}:${replicate}:${$('pool').value}:${$('gate').value}:${policy}`; }
function updateNotes() {
  try { $('note').value = localStorage.getItem(noteKey()) || ''; $('note-status').textContent = 'Notes remain in this browser.'; }
  catch { $('note').value = ''; $('note-status').textContent = 'Browser storage unavailable. Export to keep your note.'; }
}
function select(field, value) {
  stop();
  if (field === 'system') system = value;
  else if (field === 'replicate') replicate = value;
  else policy = value;
  active = null;
  if (data) render();
}
function segments(id, values, field) {
  values.forEach(value => {
    const button = document.createElement('button');
    button.textContent = labels[value] || value;
    button.dataset.value = value;
    button.addEventListener('click', () => select(field, value));
    $(id).append(button);
  });
}
function render() {
  const c = cohort(), selection = evaluation();
  for (const [id, value] of [['systems', system], ['replicates', replicate], ['policies', policy]]) {
    for (const button of $(id).children) button.setAttribute('aria-pressed', String(button.dataset.value === String(value)));
  }
  const candidates = poolCandidates();
  if (active === null || !candidates.some(r => r.index === active)) active = selection.selected_indices[0] ?? candidates[0].index;
  $('selection-summary').textContent = `${c.eligible_candidates} / 16 eligible · ${selection.selected_count} selected · ${selection.dual_state_coverage ? 'both states covered' : 'both states not covered'}${c.review_budget_shortfall ? ' · review-budget shortfall' : ''}`;
  $('candidates').replaceChildren();
  for (const candidate of candidates) {
    const chosen = selection.selected_indices.includes(candidate.index);
    const eligible = candidate.physical_pass && ($('gate').value === 'released_geometry' || candidate.regional_plddt_pass);
    const button = document.createElement('button');
    button.className = [chosen ? 'chosen' : '', candidate.index === active ? 'current' : '', eligible ? '' : 'rejected'].join(' ');
    button.setAttribute('aria-pressed', String(candidate.index === active));
    button.setAttribute('aria-description', `${candidate.label}, confidence ${candidate.confidence.toFixed(3)}, ${chosen ? 'shortlisted' : 'not shortlisted'}, ${eligible ? 'eligible' : 'rejected by gate'}`);
    const label = document.createElement('span'); label.textContent = candidate.label;
    const confidence = document.createElement('small'); confidence.textContent = candidate.confidence.toFixed(3);
    button.append(label, confidence);
    button.addEventListener('click', () => { stop(); active = candidate.index; renderCandidate(); for (const b of $('candidates').children) b.classList.remove('current'); button.classList.add('current'); for (const b of $('candidates').children) b.setAttribute('aria-pressed', String(b === button)); });
    $('candidates').append(button);
  }
  $('policy-metrics').replaceChildren();
  const maximum = Math.max(0.5, ...c.evaluations.map(e => e.worst_normalized || 0));
  for (const e of c.evaluations) {
    const row = document.createElement('div'); if (e.policy === policy) row.className = 'selected';
    const label = document.createElement('span'); label.textContent = labels[e.policy];
    const track = document.createElement('span'); const bar = document.createElement('i'); bar.style.setProperty('--width', `${100 * (e.worst_normalized || 0) / maximum}%`); track.append(bar);
    const number = document.createElement('b'); number.textContent = e.worst_normalized === null ? 'n/a' : e.worst_normalized.toFixed(3);
    row.append(label, track, number); $('policy-metrics').append(row);
  }
  updateNotes(); renderCandidate();
}
function renderCandidate() {
  const candidate = data.candidates[active];
  $('candidate-label').textContent = `${candidate.system} · ${candidate.label}`;
  $('source-cif').href = `https://github.com/Harsh23Kashyap/conformation-review/blob/main/${candidate.id}`;
  const metrics = diagnostics().per_candidate.find(r => r.index === active);
  $('candidate-metrics').replaceChildren();
  for (const [label, value] of [['Confidence', candidate.confidence.toFixed(3)], ['Distance to A / Å', metrics ? metrics.closest_a.toFixed(2) : 'rejected'], ['Distance to B / Å', metrics ? metrics.closest_b.toFixed(2) : 'rejected']]) {
    const item = document.createElement('div'); const number = document.createElement('strong'); number.textContent = value;
    const name = document.createElement('span'); name.textContent = label; item.append(number, name); $('candidate-metrics').append(item);
  }
  $('candidate-evidence').textContent = `Geometry ${candidate.physical_pass ? 'passed' : 'rejected'} · relative regional pLDDT ${candidate.regional_plddt_pass ? 'passed' : 'rejected'}. Source SHA-256 ${candidate.structure_sha256.slice(0, 16)}… Full hash and original ID are in the export.`;
  renderMolecule(); renderESS(candidate);
}
function renderMolecule() {
  const candidate = data.candidates[active], references = data.references[system];
  const overlay = $('overlay').value;
  const ref = overlay === 'none' ? [] : references.coordinates[Number(overlay)];
  const angle = Number($('rotation').value) * Math.PI / 180;
  $('angle').textContent = `${$('rotation').value}°`;
  const rotate = points => points.map(([x, y, z]) => [x * Math.cos(angle) + z * Math.sin(angle), y * .94 - (z * Math.cos(angle) - x * Math.sin(angle)) * .34]);
  const c = rotate(candidate.coordinates), r = rotate(ref), all = c.concat(r);
  const xmin = Math.min(...all.map(p => p[0])), xmax = Math.max(...all.map(p => p[0]));
  const ymin = Math.min(...all.map(p => p[1])), ymax = Math.max(...all.map(p => p[1]));
  const scale = Math.min(530 / Math.max(1, xmax - xmin), 300 / Math.max(1, ymax - ymin));
  function draw(id, points) {
    $(id).replaceChildren();
    for (let i = 1; i < points.length; i++) {
      if (references.positions[i] !== references.positions[i - 1] + 1) continue;
      const line = document.createElementNS(svgNS, 'line');
      for (const [name, value] of Object.entries({x1: 300 + (points[i - 1][0] - (xmin + xmax) / 2) * scale, y1: 180 - (points[i - 1][1] - (ymin + ymax) / 2) * scale, x2: 300 + (points[i][0] - (xmin + xmax) / 2) * scale, y2: 180 - (points[i][1] - (ymin + ymax) / 2) * scale})) line.setAttribute(name, value);
      $(id).append(line);
    }
  }
  draw('reference-lines', r); draw('candidate-lines', c);
}
function renderESS(candidate) {
  const match = candidate.id.match(/beta_([\d.]+)/);
  const trace = match ? data.ess.find(e => e.system === system && e.replicate === replicate && e.center_angstrom === Number(match[1])) : null;
  if (!trace) {
    $('ess-line').setAttribute('d', ''); $('ess-threshold').setAttribute('d', '');
    $('ess-description').textContent = 'Default sampling has no guidance-particle ESS trace. No trace is invented for this pool.';
    return;
  }
  const path = trace.trace.map((value, i) => `${i ? 'L' : 'M'}${35 + 450 * i / 200},${150 - (value - 1) * 43}`).join(' ');
  $('ess-line').setAttribute('d', path);
  $('ess-threshold').setAttribute('d', `M35 ${150 - (4 / 3 - 1) * 43} H485`);
  $('ess-description').textContent = `${trace.center_angstrom} Å guidance batch · four particles share this 201-value trace. Minimum ESS ${trace.minimum.toFixed(2)}; ${trace.nonterminal_values_below_resample_threshold} / 200 nonterminal values below 4/3. Ancestry was not emitted; this is not a lineage or independence check.`;
}
function renderResults() {
  $('results-body').replaceChildren();
  for (const c of data.cohorts.filter(c => c.pool === 'guided' && c.gate === 'released_geometry')) {
    const row = document.createElement('tr');
    const values = [`${c.system} / ${c.replicate}`, `${c.eligible_candidates} / 16`, ...policies.map(p => c.evaluations.find(e => e.policy === p).worst_normalized.toFixed(4))];
    for (const value of values) { const cell = document.createElement('td'); cell.textContent = value; row.append(cell); }
    const cell = document.createElement('td'), button = document.createElement('button');
    button.textContent = 'Inspect'; button.setAttribute('aria-label', `Inspect ${c.system} replicate ${c.replicate}`);
    button.addEventListener('click', () => { stop(); system = c.system; replicate = c.replicate; $('pool').value = 'guided'; $('gate').value = 'released_geometry'; active = null; render(); $('desk').scrollIntoView(); $('desk').focus({preventScroll: true}); });
    cell.append(button); row.append(cell); $('results-body').append(row);
  }
}
async function load() {
  $('retry').hidden = true;
  try {
    const response = await fetch('data.json'); if (!response.ok) throw new Error(`HTTP ${response.status}`);
    data = await response.json();
    if (data.candidates.length !== 192 || data.cohorts.length !== 24 || data.ess.length !== 24) throw new Error('Incomplete evidence projection');
    render(); renderResults(); $('loaded').hidden = false;
    $('status').textContent = '192 saved candidates loaded. Primary comparisons use the guided pool and released geometry gate.';
  } catch (error) { $('status').textContent = `Saved evidence could not load (${error.message}). Retry or open the repository.`; $('retry').hidden = false; }
}
segments('systems', ['P67701', 'P03047', 'P0DP23'], 'system');
segments('replicates', [0, 1], 'replicate');
segments('policies', policies, 'policy');
for (const id of ['pool', 'gate']) $(id).addEventListener('change', () => { stop(); active = null; if (data) render(); });
$('overlay').addEventListener('change', () => { stop(); if (data) renderMolecule(); });
$('rotation').addEventListener('input', () => { stop(); if (data) renderMolecule(); });
$('turn').addEventListener('click', () => {
  if (timer) return stop();
  if (reduced.matches) return;
  let frames = 0; $('turn').textContent = 'Pause view';
  timer = setInterval(() => { $('rotation').value = Number($('rotation').value) >= 180 ? -180 : Number($('rotation').value) + 3; renderMolecule(); if (++frames >= 120) stop(); }, 90);
});
$('save').addEventListener('click', () => { try { localStorage.setItem(noteKey(), $('note').value); $('note-status').textContent = 'Saved locally for this shortlist.'; } catch { $('note-status').textContent = 'Storage unavailable. Export to retain this note.'; } });
$('clear').addEventListener('click', () => { $('note').value = ''; try { localStorage.removeItem(noteKey()); $('note-status').textContent = 'Note cleared for this shortlist.'; } catch { $('note-status').textContent = 'Cleared here; storage is unavailable.'; } });
$('export').addEventListener('click', () => {
  const chosen = evaluation();
  const body = {project: 'Conformation Review', scope: data.summary.scope, cohort: cohort(), selectedPolicy: policy, selectedCandidates: chosen.selected_indices.map(i => { const {coordinates, ...evidence} = data.candidates[i]; return evidence; }), inspectedCandidate: data.candidates[active].id, note: $('note').value, limits: 'Three proteins; not free energies or kinetics. Geometry gates are incomplete physical validation. Conventional diversity heuristic; random control nearly ties.'};
  const url = URL.createObjectURL(new Blob([JSON.stringify(body, null, 2)], {type: 'application/json'})); const link = document.createElement('a'); link.href = url; link.download = `conformation-review-${system}-${replicate}-${policy}.json`; link.click(); setTimeout(() => URL.revokeObjectURL(url), 1000); $('note-status').textContent = 'Download requested. Check browser downloads.';
});
$('retry').addEventListener('click', load);
document.addEventListener('visibilitychange', () => { if (document.hidden) stop(); });
window.addEventListener('blur', stop);
new IntersectionObserver(entries => { if (!entries[0].isIntersecting) stop(); }).observe($('molecule'));
function motionPreference() { if (reduced.matches) stop(); $('turn').disabled = reduced.matches; }
reduced.addEventListener('change', motionPreference); motionPreference(); load();
