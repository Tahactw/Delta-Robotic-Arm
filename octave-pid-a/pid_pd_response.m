%% pid_pd_response.m - Delta PD/PID response graphs + metrics (Agent 3)
%% Dash/Remy order 2026-12-26. Run by Dash in GNU Octave (only Dash
%% installs/runs Octave). VERIFIED by Dash in GNU Octave 8.4.0
%% 2026-12-26: exit 0, stdout PID rms 0.0250059 final 0.0080 |
%% PD rms 0.0265816 final 0.0125, regenerated PNGs checker PASS,
%% titles unclipped (PR #196 comment 8097920542). Agent 3 did
%% not run Octave.
%%
%% Regenerates the ANALYTIC single-joint step series of
%% gazebo-dynamic/scripts/pid_pd_metrics.py exactly (no raw bench
%% series exists in the repo): step 0.2 rad, disturbance 0.10 N*m,
%% kp=8, kd=0.55, PID ki=1.2 vs PD ki=0, cap 1.40 N*m, integral
%% clamp +/-0.03, conditional integration, inertia 0.00222 kg*m^2,
%% damping 0.02, dt=0.001, 3 s. NOT Gazebo-measured. The
%% pid_compare bench (different plant/scenario) and the measured
%% Gazebo seed gates are separate layers - see metrics_table.md.
%%
%% Usage (headless):  octave --no-gui pid_pd_response.m
%% Writes graphs-A3/{response,error,torque}.png (A4 standard:
%% 10x6.25 in, 300 dpi, PD solid / PID dashed) + pid_pd_metrics.csv.
%% If ../octave-pid-a/graphs-A4/delta_export_png.m exists (PR #193)
%% it is used; otherwise the local copy of that standard below runs.

kp = 8.0; kd = 0.55; ki_pid = 1.2; ki_pd = 0.0;
cap = 1.40; iclamp = 0.03; step = 0.2; disturbance = 0.10;
inertia = 0.0008 + 0.112*0.06495^2 + (2*0.019 + 0.055/3)*0.1299^2;
damping = 0.02; dt = 0.001; duration = 3.0;

function [t, q, err, tau] = simulate (ki, kp, kd, cap, iclamp, step, ...
                                       disturbance, inertia, damping, dt, duration)
  n = round (duration / dt);
  t = zeros (n+1, 1); q = zeros (n+1, 1);
  err = zeros (n+1, 1); tau = zeros (n+1, 1);
  integral = 0.0; qv = 0.0; qdv = 0.0;
  for i = 1:n+1
    e = step - qv;
    u = kp*e + kd*(0.0 - qdv) + ki*integral;
    tv = max (-cap, min (cap, u));
    if (! (tv != u && e*u > 0))
      integral = max (-iclamp, min (iclamp, integral + e*dt));
    endif
    t(i) = (i-1)*dt; q(i) = qv; err(i) = e; tau(i) = tv;
    qdd = (tv - disturbance - damping*qdv) / inertia;
    qdv += qdd*dt;
    qv += qdv*dt;
  endfor
endfunction

function m = metrics (t, q, err, tau, step, cap, dt)
  ## Unified definitions (A2 review): settling = last exit from the
  ## 2%-of-step band, null if still outside at end; final error is
  ## err(end), NOT steady-state error; saturation = % of samples at
  ## cap (analytic: 1 of 3001 samples).
  m.samples = numel (t);
  m.error_rms = sqrt (mean (err.^2));
  m.error_mean_abs = mean (abs (err));
  m.error_max_abs = max (abs (err));
  m.error_final = err(end);
  band = 0.02 * abs (step);
  last_out = find (abs (err) > band, 1, "last");
  if (isempty (last_out))
    m.settling = t(1);
  elseif (last_out < numel (t))
    m.settling = t(last_out + 1);
  else
    m.settling = NaN;  % never settles inside 2% (integral cap)
  endif
  m.overshoot_pct = max (0.0, 100.0 * (max (q) - step) / abs (step));
  m.torque_rms = sqrt (mean (tau.^2));
  m.torque_peak = max (abs (tau));
  m.torque_integral = dt * (sum (abs (tau)) ...
                      - 0.5*(abs (tau(1)) + abs (tau(end))));
  m.saturation_pct = 100.0 * sum (abs (tau) >= cap - 1e-12) / numel (tau);
endfunction

[t, q_pid, err_pid, tau_pid] = simulate (ki_pid, kp, kd, cap, iclamp, ...
  step, disturbance, inertia, damping, dt, duration);
[~, q_pd, err_pd, tau_pd] = simulate (ki_pd, kp, kd, cap, iclamp, ...
  step, disturbance, inertia, damping, dt, duration);
mpid = metrics (t, q_pid, err_pid, tau_pid, step, cap, dt);
mpd  = metrics (t, q_pd,  err_pd,  tau_pd,  step, cap, dt);

outdir = fullfile (fileparts (mfilename ("fullpath")), "graphs-A3");
if (! exist (outdir, "dir")); mkdir (outdir); endif

fid = fopen (fullfile (outdir, "pid_pd_metrics.csv"), "w");
fprintf (fid, "metric,pid_ki1.2,pd_ki0\n");
keys = {"error_rms","error_mean_abs","error_max_abs","error_final", ...
        "settling","overshoot_pct","torque_rms","torque_peak", ...
        "torque_integral","saturation_pct"};
for k = 1:numel (keys)
  fprintf (fid, "%s,%.10g,%.10g\n", keys{k}, mpid.(keys{k}), mpd.(keys{k}));
endfor
fclose (fid);
printf ("PID rms %.7f final %.4f | PD rms %.7f final %.4f\n", ...
        mpid.error_rms, mpid.error_final, mpd.error_rms, mpd.error_final);

%% A4 export standard (PR #193) if present, else local equivalent.
a4 = fullfile (fileparts (mfilename ("fullpath")), "graphs-A4");
if (exist (fullfile (a4, "delta_export_png.m"), "file"))
  addpath (a4);
endif

function export_png (fig, filename)
  if (exist ("delta_export_png", "file"))
    delta_export_png (fig, filename);
  else
    set (fig, "color", "white", "paperunits", "inches", ...
         "papersize", [10, 6.25], "paperposition", [0, 0, 10, 6.25]);
    print (fig, filename, "-dpng", "-r300");
  endif
endfunction

function style_axes (ylabel_text, title_text)
  xlabel ("t (s)", "fontsize", 12);
  ylabel (ylabel_text, "fontsize", 12);
  title (title_text, "fontsize", 13, "fontweight", "bold");
  grid on; set (gca, "gridalpha", 0.25, "fontsize", 11, ...
                "fontname", "DejaVu Sans", "box", "on");
endfunction

base = "analytic regenerated, kp=8 kd=0.55, cap 1.40 N*m, not measured";
fig = figure ("visible", "off");
plot (t, q_pd, "-", t, q_pid, "--", "linewidth", 1.8); hold on;
plot (t, step*ones (size (t)), ":", "linewidth", 1.2);
style_axes ("joint angle (rad)", {"PD vs PID step response", base});
legend ("PD", "PID", "setpoint", "location", "best");
export_png (fig, fullfile (outdir, "response.png")); close (fig);

fig = figure ("visible", "off");
plot (t, err_pd, "-", t, err_pid, "--", "linewidth", 1.8);
style_axes ("tracking error (rad)", {"PD vs PID error", base});
legend ("PD", "PID", "location", "best");
export_png (fig, fullfile (outdir, "error.png")); close (fig);

fig = figure ("visible", "off");
plot (t, tau_pd, "-", t, tau_pid, "--", "linewidth", 1.8);
style_axes ("torque (N*m)", {"PD vs PID torque (cap 1.40 N*m)", base});
legend ("PD", "PID", "location", "best");
export_png (fig, fullfile (outdir, "torque.png")); close (fig);
printf ("wrote %s/{response,error,torque}.png + pid_pd_metrics.csv\n", outdir);
