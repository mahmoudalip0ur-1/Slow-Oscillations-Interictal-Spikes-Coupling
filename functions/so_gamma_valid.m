function valid = so_gamma_valid(gp_cumsum, start_sec, zc_sec, end_sec, Fs)
%SO_GAMMA_VALID  Gamma-power criterion for physiological slow oscillations.
%
%   valid = so_gamma_valid(gp_cumsum, start_sec, zc_sec, end_sec, Fs)
%
%   An SO is valid when the mean gamma power (30-80 Hz, squared band-passed
%   signal) during its up-state exceeds the mean gamma power during its
%   down-state (Methods 2.3). The down-state is the negative half-wave, from
%   SO onset (positive-to-negative zero crossing) to the negative-to-positive
%   zero crossing; the up-state is the positive half-wave, from that zero
%   crossing to the SO end.
%
%   gp_cumsum : [0; cumsum(gamma_power)] of the channel (column vector)
%   start_sec, zc_sec, end_sec : SO onset, mid zero crossing and end (s),
%               vectors of equal length (columns Start_Time_sec,
%               ZeroCross_Time_sec, End_Time_sec of the SO tables)
%   Fs        : sampling rate (Hz)
%
%   valid     : logical column vector; SOs with invalid timing are false.

N  = numel(gp_cumsum) - 1;
i1 = clampIdx(round(double(start_sec(:)) * Fs) + 1, N);
i2 = clampIdx(round(double(zc_sec(:))    * Fs) + 1, N);
i3 = clampIdx(round(double(end_sec(:))   * Fs) + 1, N);

ok = (i2 > i1) & (i3 > i2);
valid = false(numel(i1), 1);
if ~any(ok), return; end

a = i1(ok); b = i2(ok); c = i3(ok);
g_down = (gp_cumsum(b)     - gp_cumsum(a)) ./ double(b - a);   % samples a .. b-1
g_up   = (gp_cumsum(c + 1) - gp_cumsum(b)) ./ double(c - b + 1); % samples b .. c
valid(ok) = g_up > g_down;
end

function v = clampIdx(v, N)
v = max(1, min(N, v));
end
