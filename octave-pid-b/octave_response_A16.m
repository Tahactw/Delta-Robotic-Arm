% octave_response_A16.m -- GNU Octave reproducibility (Delta Issue #186)
% Run (headless, from repo root): octave --no-gui octave-pid-b/octave_response_A16.m
% Sources (existing project data only, no new simulation):
%   gazebo-dynamic/results/pid_compare.json  (PID-A bench, Delta #73)
%   gazebo-dynamic/PID.md                    (documented tuning/metrics)
% Absent series are reported as not-measured, never fabricated.
% Agent 16, 2026-12-26 EET (Cairo)

script_dir = fileparts(mfilename('fullpath'));
candidates = {fullfile(script_dir,'..','gazebo-dynamic','results','pid_compare.json'), 'gazebo-dynamic/results/pid_compare.json'};
src = '';
for k = 1:numel(candidates)
  if exist(candidates{k}, 'file'), src = candidates{k}; break; end
end
if isempty(src), src = candidates{1}; end
if ~exist(src, 'file')
  printf('source: %s\nstatus: not-measured (file absent)\n', src);
  return;
end
txt = fileread(src);
printf('source: %s\nbytes: %d\n', src, length(txt));

% Minimal deterministic extraction of documented bench metrics (no JSON toolbox needed).
cases = {'PD_payload0.0','PD_payload0.05','PID_payload0.0','PID_payload0.05'};
fields = {'overshoot_pct','settling_s','ss_error_mrad','rms_error_mrad','peak_torque_nm','rms_torque_nm','saturation_pct'};
units  = {'%','s','mrad','mrad','N*m','N*m','%'};
for i = 1:numel(cases)
  pos = strfind(txt, ['"' cases{i} '"']);
  if isempty(pos)
    printf('%s: not-measured\n', cases{i}); continue;
  end
  seg = txt(pos(1):min(length(txt), pos(1)+600));
  printf('%s:\n', cases{i});
  for j = 1:numel(fields)
    tok = regexp(seg, ['"' fields{j} '":\s*([-0-9.eE+]+)'], 'tokens', 'once');
    if isempty(tok)
      printf('  %s: not-measured\n', fields{j});
    else
      printf('  %s: %.6g %s\n', fields{j}, str2double(tok{1}), units{j});
    end
  end
end
% Series not present in existing data:
printf('time_series_response: not-measured (no per-sample PD/PID series in pid_compare.json)\n');
printf('pd_seed42_gazebo: see PID.md / evidence record; not in this JSON: not-measured here\n');
