#!/usr/bin/env python3
"""Run the DFN baseline example with Python's standard library."""
import argparse
import array
import bisect
import csv
import datetime
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile
import time

INSTALL = Path(__file__).resolve().parents[1]
ROOT = INSTALL/'examples/baseline'
# Parameter names and defaults for the supplied example.
DEFAULTS = dict(head_in_m=.2, head_out_m=0, duration_s=6000000,
                particles=1000000, transport_dt_s=100, geometry_dt_s=500,
                reaction_substream=1, trace_particles=1000000, trace_substream=1001,
                trace_horizon_s=1e12, trace_stages=[0, 1], save_all_fields=False,
                chemistry_response='chemistry/response.json', chemical_age_mode='surface_weighted')


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()


def save(path, data):
    path = Path(path)
    path.write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')


def read_rows(path):
    path = Path(path)
    if not path.exists() and Path(str(path)+'.gz').exists():
        path = Path(str(path)+'.gz')
    with (gzip.open(path, 'rt') if path.suffix == '.gz' else path.open()) as f:
        yield from csv.DictReader(f)


def write_rows(path, columns, rows):
    with Path(path).open('w', newline='') as f:
        w = csv.writer(f)
        w.writerow(columns)
        w.writerows(rows)


def config(path):
    c = json.loads(path.read_text())
    c.setdefault('chemical_age_mode', 'travel_time')
    if set(c) != set(DEFAULTS):
        raise ValueError('Unknown or missing parameter names: '+str(set(c) ^ set(DEFAULTS)))
    if c['chemical_age_mode'] not in ('travel_time', 'surface_weighted'):
        raise ValueError('chemical_age_mode must be travel_time or surface_weighted')
    for k in ['duration_s', 'particles', 'transport_dt_s', 'geometry_dt_s',
              'reaction_substream', 'trace_particles', 'trace_substream']:
        if type(c[k]) is not int or c[k] <= 0:
            raise ValueError(k+' must be a positive integer')
    for k in ['head_in_m', 'head_out_m', 'trace_horizon_s']:
        if isinstance(c[k], bool) or not isinstance(c[k], (int, float)) or not math.isfinite(c[k]):
            raise ValueError(k+' must be finite')
    if c['head_in_m'] <= c['head_out_m'] or c['trace_horizon_s'] <= .1:
        raise ValueError('Require inlet head > outlet head, and tracer horizon > 0.1 s')
    if c['geometry_dt_s'] % c['transport_dt_s'] or c['duration_s'] % (10*c['geometry_dt_s']):
        raise ValueError('geometry_dt must be a multiple of transport_dt; duration must be a multiple of 10*geometry_dt')
    if not 1 <= c['reaction_substream'] <= 100000 or not 1 <= c['trace_substream'] <= 100000:
        raise ValueError('Substream labels must be between 1 and 100000')
    if c['reaction_substream'] == c['trace_substream']:
        raise ValueError('Use distinct reaction and tracer substreams')
    if type(c['save_all_fields']) is not bool:
        raise ValueError('save_all_fields must be true or false')
    if not isinstance(c['trace_stages'], list) or not c['trace_stages']:
        raise ValueError('trace_stages must be a nonempty list of reaction fractions')
    if any(not isinstance(x, (int, float)) or isinstance(x, bool) or not math.isfinite(x)
           or x < 0 or x > 1 or abs(x*10-round(x*10)) > 1e-9 for x in c['trace_stages']):
        raise ValueError('Each trace stage must be 0, 0.1, ..., 1')
    if len(set(c['trace_stages'])) != len(c['trace_stages']):
        raise ValueError('Duplicate trace stages')
    p = (ROOT/c['chemistry_response']).resolve()
    response = json.loads(p.read_text())
    for k in ['a1_m3','a2_m3','k1_s_inv','k2_s_inv','reference_water_volume_m3',
              'reference_initial_mean_aperture_m','fit_horizon_s']:
        if isinstance(response[k], bool) or not isinstance(response[k], (int,float)) or not math.isfinite(response[k]):
            raise ValueError('Invalid chemical coefficient '+k)
    if not response['k1_s_inv'] >= response['k2_s_inv'] > 0 or response['reference_water_volume_m3'] <= 0:
        raise ValueError('Require k1 >= k2 > 0 and a positive chemical reference volume')
    if response['reference_initial_mean_aperture_m'] <= 0 or response['fit_horizon_s'] <= 0:
        raise ValueError('Require positive response reference aperture and fit horizon')
    if c['chemical_age_mode'] == 'surface_weighted' and response != json.loads((ROOT/'chemistry/response.json').read_text()):
        raise ValueError('surface_weighted is validated only for this fixed single-gypsum response; '
                         'multi-mineral, coverage changes and mixing require separate validation')
    if response['geometry_sha256'] != digest(ROOT/'input/geometry.txt'):
        raise ValueError('Geometry differs from the chemistry reference; recalibrate A/V and regenerate its fixed index')
    return c, response


# need modified: fixed physical width and chemistry environment are set below;
# review volume/flow normalization together before changing width from 1 m.
def environment(c, response, tracer=False):
    e = {k:v for k,v in os.environ.items() if not k.startswith('RST_')}
    e.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', NUMEXPR_NUM_THREADS='1')
    values = dict(RST_CHEM_MODE='custom_delta_v', RST_DELTA_V_L='0',
        RST_CHEMICAL_AGE_MODE=c.get('chemical_age_mode','travel_time'), RST_CHEM_MINERAL='gypsum',
        RST_CHEMICAL_REFERENCE_APERTURE=format(response['reference_initial_mean_aperture_m'], '.17g'),
        RST_CHEMICAL_FIT_HORIZON=format(response['fit_horizon_s'], '.17g'),
        RST_DELTA_V_A1=format(response['a1_m3'], '.17g'),
        RST_DELTA_V_A2=format(response['a2_m3'], '.17g'),
        RST_DELTA_V_K1=format(response['k1_s_inv'], '.17g'),
        RST_DELTA_V_K2=format(response['k2_s_inv'], '.17g'),
        RST_DELTA_V_VREF=format(response['water_volume_m3'], '.17g'),
        RST_FRACTURE_THICKNESS='1', RST_USE_VP_WIDTH_CORRECTION='0',
        RST_USE_EFFECTIVE_DIFFUSION_HEIGHT_FACTOR='0', RST_STRICT_TOPO_BACKBONE='1',
        RST_ACTIVE_ONLY_PARTICLES='1', RST_ACTIVE_PARTICLE_COMPACT_INTERVAL='100',
        RST_RECORD_PARTICLE_POSITIONS='0', RST_RECORD_INITIAL_PARTICLE_POSITIONS='0',
        RST_WRITE_PARTICLE_CHEMISTRY_SNAPSHOTS='0', RST_RECORD_PARTICLE_HISTORIES='0',
        RST_RECORD_SEGMENT_TIMES='0', RST_USE_PROJECTION_CACHE='0',
        RST_SCREEN_INDEX=str(ROOT/'input/observer_index.txt'),
        RST_TRANSPORT_SUBSTREAM=str(c['trace_substream'] if tracer else c['reaction_substream']),
        RST_SCREEN_TRACER='1' if tracer else '0',
        RST_STORE_ARRIVAL_TIMES='1' if tracer else '0',
        RST_PRODUCTION_OBSERVER='0' if tracer else '1',
        RST_SAVE_ALL_FIELDS='1' if c['save_all_fields'] and not tracer else '0',
        RST_INTERVAL_DIAGNOSTICS='0' if tracer else '1')
    if tracer:
        values.update(RST_DELTA_V_A1='0', RST_DELTA_V_A2='0', RST_DELTA_V_K1='0', RST_DELTA_V_K2='0', RST_FROZEN_GEOMETRY_TRACER='1')
    else:
        values.update(RST_GEOMETRY_DT=str(c['geometry_dt_s']), RST_INJECTION_EVENT_BATCH='1',
                      RST_INTERVAL_FIELD_EVERY=str(c['duration_s']//10), RST_INTERVAL_CRITICAL_SIDS='0')
    e.update(values)
    return e


# need modified: generated domain diffusion=1e-30 and matrix porosity=0 are below.
# Change these here only for a new physical model; routine timing comes from JSON.
def inputs(folder, c, volume, geometry=None, precheck=False, tracer=False):
    for sub in ['Input/Domain_files','Input/Simulation_files','Input/DFN_files','Output','Code/Release']:
        (folder/sub).mkdir(parents=True, exist_ok=True)
    shutil.copy2(geometry or ROOT/'input/geometry.txt', folder/'Input/DFN_files/geometry.txt')
    (folder/'Input/Domain_files/domain.txt').write_text(
        f"0.1 0.1\n1e-30 0\n{c['head_in_m']:.17g} {c['head_out_m']:.17g}\n")
    horizon = c['trace_horizon_s'] if tracer else c['duration_s']
    values = [c['trace_particles'] if tracer else c['particles'], .05, 0, .1, horizon,
              1001 if tracer else 200, 1, 0 if tracer else c['duration_s'],
              horizon/10, horizon if tracer else c['transport_dt_s'], volume, 1, 1 if precheck else 2]
    (folder/'Input/Simulation_files/simulation.txt').write_text('\n'.join(format(v, '.17g') for v in values)+'\n')
    (folder/'Input/File_names.txt').write_text('domain.txt\nsimulation.txt\ngeometry.txt\n')


def execute(folder, binary, env):
    record = dict(binary_sha256=digest(binary), input_sha256={str(p.relative_to(folder)):digest(p)
        for p in (folder/'Input').rglob('*') if p.is_file()},
        environment={k:v for k,v in env.items() if k.startswith('RST_')},
        started_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
    start = time.monotonic()
    with (folder/'run.log').open('w') as log:
        try:
            result = subprocess.run([str(binary), str(folder/'Input/File_names.txt')],
                cwd=folder/'Code/Release', env=env, stdout=log, stderr=subprocess.STDOUT)
        except OSError as exc:
            raise RuntimeError('Cannot launch the solver. See README.md for build instructions. '+str(exc)) from exc
    record.update(returncode=result.returncode, wall_s=time.monotonic()-start)
    save(folder/'execution.json', record)
    if result.returncode:
        raise RuntimeError('Solver failed; inspect '+str(folder/'run.log'))


def precheck(folder, c, response, binary):
    inputs(folder, c, 1, precheck=True)
    env = environment(c, dict(response, water_volume_m3=1))
    execute(folder, binary, env)
    p = folder/'Output/initial_transport_diagnostics.txt'
    if not p.exists():
        raise RuntimeError('Solver produced no initial diagnostics')
    d = {k:float(v) for k,v in (row.split(maxsplit=1) for row in p.read_text().splitlines()[1:])}
    if not math.isclose(d['particle_time_share'], c['duration_s']/c['particles'], rel_tol=1e-11):
        raise RuntimeError('Solver does not use the required T/Np injection interval')
    if d['inlet_flux_total'] <= 0 or d['active_mesh_count'] < 1:
        raise RuntimeError('No positive connected inlet flow')
    return d


def audit_chemical_age(folder, c, stop):
    path = folder/'Output/chemical_age_summary.csv'
    if not path.exists():
        if c.get('chemical_age_mode','travel_time') == 'surface_weighted':
            raise RuntimeError('Solver produced no chemical-age diagnostics; cannot validate the new mode')
        return dict(state='unavailable', reason='Original travel-time solver without chemical-age diagnostics')
    rows = list(read_rows(path))
    if len(rows) != stop//c['geometry_dt_s']:
        raise RuntimeError('Missing chemical-age geometry intervals')
    mode = c.get('chemical_age_mode','travel_time')
    for i, row in enumerate(rows, 1):
        if row['mode'] != mode or float(row['time_s']) != i*c['geometry_dt_s']:
            raise RuntimeError('Chemical-age mode or geometry-boundary mismatch')
        if any(not math.isfinite(float(v)) or float(v)<0 for k,v in row.items() if k != 'mode'):
            raise RuntimeError('Non-finite or negative age diagnostic')
    samples = list(read_rows(folder/'Output/chemical_age_samples.csv'))
    for row in samples:
        d = {k:float(v) for k,v in row.items()}
        if any(not math.isfinite(v) for v in d.values()):
            raise RuntimeError('Non-finite sampled particle age')
        dt, ratio = d['dt_local_s'], d['bref_over_b']
        if not math.isclose(d['physical_end_s']-d['physical_start_s'],dt,rel_tol=1e-11,abs_tol=1e-10):
            raise RuntimeError('Physical age changed by the reaction clock')
        if not math.isclose(d['chemical_end_s']-d['chemical_start_s'],dt*ratio,rel_tol=1e-11,abs_tol=1e-10):
            raise RuntimeError('Sampled accumulated chemical exposure failed')
    return dict(state='passed', intervals=len(rows), samples=len(samples),
        contributions=sum(int(r['contributions']) for r in rows),
        extrapolated_contributions=sum(int(r['extrapolated_contributions']) for r in rows),
        maximum_chemical_age_s=max(float(r['max_chemical_age_s']) for r in rows),
        maximum_physical_age_s=max(float(r['max_physical_age_s']) for r in rows),
        min_bref_over_b=min(float(r['min_bref_over_b']) for r in rows if int(r['contributions'])),
        max_bref_over_b=max(float(r['max_bref_over_b']) for r in rows),
        relocation_gaps=sum(int(r['relocation_gaps']) for r in rows),
        relocation_gap_s=math.fsum(float(r['relocation_gap_s']) for r in rows),
        closed_contributions=sum(int(r['closed_contributions']) for r in rows),
        valid_remaps=sum(int(r['valid_remaps']) for r in rows),
        extrapolation_policy='Count residence contributions above fit horizon; no clock clipping',
        relocation_policy='Preserve physical timing; no identifiable residence segment, no new surface exposure')


def audit_raw_volume(folder, stop):
    field = list(read_rows(folder/'Output/screen'/f't{stop}.csv'))
    volume = math.fsum(float(r['signed_mineral_m3']) for r in field)
    series = list(read_rows(folder/'Output/mineral_volume_timeseries.csv'))
    recorded = float(series[-1]['cumulative_mineral_volume_change_m3'])
    if not math.isclose(volume,recorded,rel_tol=2e-10,abs_tol=1e-20):
        raise RuntimeError('Raw signed volume differs between segment and particle histories')
    clamps = folder/'Output/screen/geometry_clamps.csv'
    events = list(read_rows(clamps)) if clamps.exists() else []
    index = {int(r['segment_id']):float(r['length_m']) for r in read_rows(ROOT/'input/segment_index.csv')}
    for event in events:
        r = {k:float(v) for k,v in event.items()}
        length = index[int(r['segment_id'])]
        actual = (r['b_after_m']-r['b_before_m'])*length
        if (not all(math.isfinite(x) for x in r.values())
            or not math.isclose(actual,r['raw_delta_v_m3']+r['geometry_correction_m3'],rel_tol=2e-10,abs_tol=1e-22)
            or not math.isclose(actual,r['applied_delta_v_m3'],rel_tol=2e-10,abs_tol=1e-22)):
            raise RuntimeError('Geometry clamp volume accounting failed')
    return dict(state='passed', raw_signed_volume_m3=volume, clamp_events=len(events),
        raw_clamped_increment_m3=math.fsum(float(r['raw_delta_v_m3']) for r in events),
        geometry_correction_m3=math.fsum(float(r['geometry_correction_m3']) for r in events))


def audit_aperture_volume(folder, stop, geometry_dt):
    # Check the actual full opening against chemical volume.
    # Cutoff, closure and clamping have separate causes.
    index = {int(r['segment_id']):float(r['length_m'])
             for r in read_rows(ROOT/'input/segment_index.csv')}
    geometric, chemical = [], []
    maximum_absolute_error = 0.0
    n_updates = max(1, stop//geometry_dt)
    neps = (n_updates+1)*sys.float_info.epsilon
    roundoff_adjusted = 0
    for row in read_rows(folder/'Output/screen'/('t'+str(stop)+'.csv')):
        dv = float(row['signed_mineral_m3'])
        b = float(row['b_m'])
        if row['status'] != '1' or row['closure_cause'] != '0' or b <= 1.00001e-12 or abs(dv) <= 1e-18:
            continue
        actual = (b-float(row['b0_m']))*index[int(row['segment_id'])]
        strict = 1e-22+2e-7*abs(dv)
        roundoff = 8*neps/(1-neps)*max(abs(b),abs(float(row['b0_m'])))*index[int(row['segment_id'])]
        if abs(actual-dv) > strict:
            roundoff_adjusted += 1
        if abs(actual-dv) > strict+roundoff:
            raise RuntimeError('Full-aperture volume conservation failed at segment '+row['segment_id'])
        geometric.append(actual)
        chemical.append(dv)
        maximum_absolute_error = max(maximum_absolute_error,abs(actual-dv))
    if not geometric:
        raise RuntimeError('No eligible reacting segments for the volume audit')
    total = math.fsum(chemical)
    ratio = math.fsum(geometric)/total if total else None
    if ratio is None or abs(ratio-1) > 1e-9:
        raise RuntimeError('Aggregate aperture-volume ratio is outside tolerance')
    return dict(state='passed',segments_checked=len(geometric),
        full_aperture_mapping='Delta b=total signed Delta V/(length*thickness)',
        geometry_to_chemical_ratio=ratio, roundoff_adjusted_segments=roundoff_adjusted,
        update_count_bound=n_updates, roundoff_rule='8*gamma_(n+1)*max(abs(b),abs(b0))*length',
        maximum_segment_absolute_volume_error_m3=maximum_absolute_error,
        excluded='closed, cutoff, pruned, minimum-aperture-clamped, negligible reaction')


def audit_reaction(folder, c, stop):
    out = folder/'Output'
    term = list(read_rows(out/'screen/termination.csv'))[-1]
    if term['normal_return'] != '1' or float(term['last_time_s']) != stop:
        raise RuntimeError('Reaction did not complete its requested interval: '+str(term))
    updates = list(read_rows(out/'screen/updates.csv'))
    if len(updates) != stop//c['geometry_dt_s']:
        raise RuntimeError('Unexpected number of geometry updates')
    spacing = c['duration_s']/c['particles']
    seen = bytearray(c['particles'])
    first = 0
    max_volume_error = 0.
    for row in read_rows(out/'screen/injections.csv'):
        i = int(row['particle_id'])
        if not 0 <= i < len(seen):
            raise RuntimeError('Invalid particle ID in injection audit')
        if seen[i]:
            continue
        seen[i] = 1
        first += 1
        t, start = float(row['scheduled_injection_s']), float(row['processing_update_start_s'])
        if not math.isclose(t, i*spacing, abs_tol=1e-8, rel_tol=1e-14) or not start <= t < start+c['transport_dt_s']:
            raise RuntimeError('Injection schedule or half-open batch check failed')
        block = int(start//c['geometry_dt_s'])
        expected = float(updates[block]['Q_before_m3_s'])*spacing
        error = abs(float(row['representative_volume_m3'])/expected-1)
        max_volume_error = max(max_volume_error, error)
    lo, hi = 0, c['particles']
    while lo < hi:
        mid = (lo+hi)//2
        if mid*spacing < stop:
            lo = mid+1
        else:
            hi = mid
    if first != lo or max_volume_error > 2e-10:
        raise RuntimeError('Particle count or representative-volume audit failed')
    physical_volume_audit = audit_aperture_volume(folder,stop,c['geometry_dt_s'])
    age_audit = audit_chemical_age(folder,c,stop)
    raw_volume_audit = audit_raw_volume(folder,stop)
    report = dict(state='passed', last_time_s=stop, geometry_updates=len(updates),
                  first_injected=first, injection_spacing_s=spacing,
                  maximum_parcel_volume_relative_error=max_volume_error,
                  physical_aperture_volume_conservation=physical_volume_audit)
    report.update(chemical_age=age_audit, raw_volume=raw_volume_audit)
    save(folder/'validation.json', report)
    return report


def frozen_geometry(field, output):
    index = list(read_rows(ROOT/'input/segment_index.csv'))
    rows = list(read_rows(field))
    if len(index) != len(rows) or any(a['segment_id'] != b['segment_id'] for a,b in zip(index,rows)):
        raise RuntimeError('Snapshot and fixed DFN3 segment index do not agree')
    active = [([float(a[k]) for k in ['x1_m','y1_m','x2_m','y2_m']]+[float(b['b_m'])])
              for a,b in zip(index,rows) if int(b['status']) == 1 and float(b['b_m']) > 0]
    if not active:
        raise RuntimeError('Frozen snapshot has no active positive-aperture segments')
    with output.open('w') as f:
        f.write('file\n'+str(len(active))+'\n')
        for row in active:
            f.write(' '.join(format(x,'.17g') for x in row)+'\n')


def tracer_statistics(folder, c, stage):
    screen = folder/'Output/screen'
    meta = list(read_rows(screen/'tracer_metadata.csv'))[-1]
    n, injected, arrived = (int(meta[k]) for k in ['requested','injected','arrived'])
    if meta['normal_return'] != '1' or injected != n:
        raise RuntimeError('Passive pulse failed or did not inject all requested particles')
    a = array.array('d')
    with (screen/'arrival_times.f64').open('rb') as f:
        a.fromfile(f, arrived)
        if f.read(1):
            raise RuntimeError('Unexpected arrival data length')
    if sys.byteorder != 'little':
        a.byteswap()
    values = sorted(a)
    if not values or not all(math.isfinite(t) and t >= 0 for t in values):
        raise RuntimeError('Invalid or empty tracer arrival data')
    sorted_array = array.array('d',values)
    if sys.byteorder != 'little':
        sorted_array.byteswap()
    with (folder/'arrival_times.f64').open('wb') as f:
        sorted_array.tofile(f)
    stats = dict(requested=n, injected=injected, arrived=arrived, recovery=arrived/n,
        remaining=int(meta['remaining']), other_terminated=int(meta['other_terminated']),
        reaction_time_s=stage, first_arrival_s=values[0], last_arrival_s=values[-1],
        sorted_arrival_sha256=digest(folder/'arrival_times.f64'),
        CDF_definition='arrivals up to t / requested particles; missing mass retained')
    for q in [.1,.5,.9]:
        rank = math.ceil(q*n)
        stats['t'+str(round(q*100))+'_s'] = values[rank-1] if rank <= arrived else None
    head = c['head_in_m']-c['head_out_m']
    lo, hi = math.log10(.01*.15/head), math.log10(1e10*.15/head)
    edges = [10**(lo+(hi-lo)*i/480) for i in range(481)]
    cdf = [bisect.bisect_right(values, x) for x in edges]
    write_rows(folder/'cdf.csv',['time_s','unconditional_CDF'],((x,k/n) for x,k in zip(edges,cdf)))
    counts = [bisect.bisect_left(values, edges[i+1])-bisect.bisect_left(values,edges[i]) for i in range(480)]
    counts[-1] += bisect.bisect_right(values,edges[-1])-bisect.bisect_left(values,edges[-1])
    write_rows(folder/'pdf.csv',['time_lo_s','time_hi_s','density_per_s'],
               ((edges[i],edges[i+1],count/n/(edges[i+1]-edges[i])) for i,count in enumerate(counts)))
    stats.update(pdf_underflow=sum(t < edges[0] for t in values), pdf_overflow=sum(t > edges[-1] for t in values))
    save(folder/'metrics.json',stats)
    return stats


def trace(root, c, response, binary):
    results = []
    for fraction in c['trace_stages']:
        stage = int(round(fraction*c['duration_s']))
        out = root/'tracers'/f't{stage}'
        if out.exists():
            raise ValueError('Tracer output already exists: '+str(out))
        out.mkdir(parents=True)
        source = root/'reaction/Output/screen'/f'snapshot{round(fraction*10)}.csv'
        if not source.exists():
            source = Path(str(source)+'.gz')
        if not source.exists():
            raise ValueError('Requested actual reaction snapshot is missing: '+str(source))
        frozen = out/'geometry.txt'
        frozen_geometry(source, frozen)
        inputs(out,c,response['water_volume_m3'],geometry=frozen,tracer=True)
        print(f'Tracing {c["trace_particles"]} particles at reaction t={stage} s ...',flush=True)
        execute(out,binary,environment(c,response,tracer=True))
        save(out/'source.json',dict(source_field_sha256=digest(source),geometry_sha256=digest(frozen)))
        results.append(tracer_statistics(out,c,stage))
    save(root/'tracer_summary.json',results)
    write_rows(root/'tracer_summary.csv',['reaction_time_s','requested','arrived','recovery','t10_s','t50_s','t90_s'],
               ([r[k] for k in ['reaction_time_s','requested','arrived','recovery','t10_s','t50_s','t90_s']] for r in results))
    summary_path = root/'summary.json'
    if summary_path.exists():
        summary = json.loads(summary_path.read_text())
        summary.update(state='complete', trace_stages_completed=[r['reaction_time_s'] for r in results])
        save(summary_path, summary)
    return results


def compress_logs(root):
    # Inputs, snapshots and arrival data remain directly readable. Compress only large CSV logs.
    for p in (root/'reaction/Output').rglob('*.csv'):
        if p.stat().st_size > 1024*1024:
            with p.open('rb') as source, gzip.open(str(p)+'.gz','wb',compresslevel=4) as target:
                shutil.copyfileobj(source,target)
            h = hashlib.sha256()
            with gzip.open(str(p)+'.gz','rb') as check:
                for block in iter(lambda:check.read(1024*1024),b''):
                    h.update(block)
            if h.hexdigest() != digest(p):
                raise RuntimeError('Compressed log verification failed')
            p.unlink()


def status(root):
    metadata = json.loads((root/'metadata.json').read_text())
    summary_file = root/'summary.json'
    if metadata['precheck_only']:
        print('State: checked')
        return
    if summary_file.exists():
        summary = json.loads(summary_file.read_text())
        state, latest = summary['state'], summary['reaction_time_s']
    else:
        state = 'reaction running or interrupted'
        latest = 0.0
        data = root/'reaction/Output/mineral_volume_timeseries.csv'
        if data.exists():
            with data.open('rb') as stream:
                stream.seek(max(data.stat().st_size-4096, 0))
                for line in reversed(stream.read().decode(errors='replace').splitlines()[:-1]):
                    try:
                        latest = float(line.split(',')[0])
                        break
                    except ValueError:
                        continue
    print('State:', state)
    print('Reaction time:', latest, '/', metadata['stop_s'], 's')
    print('Planned duration:', metadata['parameters']['duration_s'], 's')
    for path in sorted((root/'tracers').glob('*/metrics.json')):
        metrics = json.loads(path.read_text())
        print(path.parent.name, 'recovery=', metrics['recovery'], 't50=', metrics['t50_s'], 's')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['check','run','dfn','trace','status'],nargs='?',default='check')
    p.add_argument('--config',type=Path,default=ROOT/'parameters.json')
    p.add_argument('--output',type=Path,help='Run output directory (existing for trace and status)')
    p.add_argument('--binary',type=Path,default=INSTALL/'build/ptdfn')
    p.add_argument('--stop',type=int,help='Short reaction prefix at an existing geometry boundary; planned T and Np are unchanged')
    p.add_argument('--reaction-only',action='store_true',help='Skip passive BTCs')
    a = p.parse_args()
    if a.action == 'dfn':
        a.action = 'run'
    if a.action == 'status':
        status((a.output or INSTALL/'results/baseline').resolve())
        return
    if sys.version_info < (3,8):
        raise RuntimeError('Python 3.8 or later is required')
    binary = a.binary.resolve()
    if not binary.is_file():
        raise ValueError('Solver is missing. Build it using the commands in README.md, or use --binary.')
    if a.stop and a.action != 'run':
        p.error('--stop applies only to run')
    out = (a.output or INSTALL/'results'/('check' if a.action == 'check' else 'baseline')).resolve()
    if a.action == 'trace':
        meta = json.loads((out/'metadata.json').read_text())
        if meta.get('aperture_volume_mapping') != 'Delta b=Delta V/(segment length*out-of-plane thickness)':
            raise ValueError('Reaction geometry has an unidentified model; run this package before tracing')
        if meta['stop_s'] != meta['parameters']['duration_s']:
            raise ValueError('A short prefix is not a complete baseline for tracing')
        trace(out,meta['parameters'],meta['effective_response'],binary)
        print('Tracer results: '+str(out))
        return
    c,response = config(a.config.resolve())
    if c['chemical_age_mode'] == 'surface_weighted':
        # An old binary would silently ignore a new RST_ variable. Require a
        # positive capability handshake before creating any simulation output.
        with tempfile.TemporaryDirectory(prefix='ptdfn_capability_') as temporary:
            capability = subprocess.run([str(binary),'--chemical-age-capabilities'],cwd=temporary,
                env=environment(c,dict(response,water_volume_m3=1)),
                capture_output=True,text=True,timeout=15)
        try:
            supported = json.loads(capability.stdout)['chemical_age_modes']
        except (ValueError,KeyError,TypeError):
            supported = []
        if capability.returncode or 'surface_weighted' not in supported:
            raise ValueError('Selected binary does not implement surface_weighted; build the modified solver and use --binary')
    stop = a.stop if a.stop is not None else c['duration_s']
    if stop <= 0 or stop > c['duration_s'] or stop % c['geometry_dt_s']:
        raise ValueError('--stop must be an existing positive geometry-update boundary <= duration')
    if out.exists():
        raise ValueError('Use a new output directory; refusing to overwrite '+str(out))
    out.mkdir(parents=True)
    print('Checking input, runtime and T/Np ...',flush=True)
    d = precheck(out/'precheck',c,response,binary)
    print(f'PASS: injection spacing={d["particle_time_share"]:.12g} s; Q0={d["inlet_flux_total"]:.12g} m3/s',flush=True)
    effective = dict(response,water_volume_m3=d['inlet_flux_total']*c['duration_s'])
    factor = effective['water_volume_m3']/response['reference_water_volume_m3']
    effective.update(a1_m3=response['a1_m3']*factor,a2_m3=response['a2_m3']*factor)
    save(out/'metadata.json',dict(parameters=c,effective_response=effective,
        precheck_only=a.action == 'check',stop_s=stop,binary_sha256=digest(binary),
        geometry_sha256=digest(ROOT/'input/geometry.txt'),python=sys.version,
        platform=platform.platform(),precheck=d,
        chemical_age_mode=c['chemical_age_mode'],
        reference_initial_mean_aperture_m=response['reference_initial_mean_aperture_m'],
        effective_reference_volume_m3=effective['water_volume_m3'],
        fit_parameters={k:effective[k] for k in ['a1_m3','a2_m3','k1_s_inv','k2_s_inv','fit_horizon_s']},
        linear_rate_m3_s=0, reaction_substream=c['reaction_substream'],trace_substream=c['trace_substream'],
        chemistry_response_sha256=digest((ROOT/c['chemistry_response']).resolve()),
        aperture_volume_mapping='Delta b=Delta V/(segment length*out-of-plane thickness)'))
    if a.action == 'check':
        return
    shutil.copy2(ROOT/'input/segment_index.csv', out/'segment_index.csv')
    reaction = out/'reaction'
    inputs(reaction,c,effective['water_volume_m3'])
    env = environment(c,effective)
    if stop < c['duration_s']:
        env['RST_T_STOP'] = str(stop)
    print(f'Running reaction to {stop} s, planned T={c["duration_s"]} s, Np={c["particles"]} ...',flush=True)
    execute(reaction,binary,env)
    validation = audit_reaction(reaction,c,stop)
    print('PASS: reaction, injection and geometry-update checks',flush=True)
    last = list(read_rows(reaction/'Output/screen/global.csv'))[-1]
    save(out/'summary.json',dict(state='prefix_complete' if stop < c['duration_s'] else 'reaction_complete',reaction_time_s=stop,
         inlet_flow_m3_s=float(last['Qin_m3_s']),flow_ratio=float(last['Q_ratio']),
         precipitation_m3=float(last['precipitation_m3']),validation=validation))
    if not a.reaction_only and stop == c['duration_s']:
        trace(out,c,effective,binary)
    compress_logs(out)
    print('Complete: '+str(out),flush=True)


if __name__ == '__main__':
    try:
        main()
    except (ValueError,RuntimeError,OSError,KeyError,subprocess.TimeoutExpired) as error:
        print('ERROR: '+str(error),file=sys.stderr)
        sys.exit(1)
