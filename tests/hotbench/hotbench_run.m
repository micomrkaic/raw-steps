function R = hotbench_run(newfn, oldfn, sel)
% HOTBENCH_RUN  Score two hot-pixel detectors on the frames from hotbench_gen.
%
%   hotbench_gen                                     % once
%   hotbench_run(@(m) raw_dehot_edges(m, 3, 1.25))   % against raw_dehot (default)
%   hotbench_run(@(m) raw_dehot(m, 4, 1.5), @(m) raw_dehot(m), 'stars|flat')
%
% Prints one line per case, "old | new": for 'fp' cases the number of pixels
% changed (all false fixes), for 'det' cases the share of planted hot pixels
% found and the mean repair error. sel: regular expression on case names.
  addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..'));
  addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'experimental'));
  if nargin < 2 || isempty(oldfn), oldfn = @(m) raw_dehot(m, 3, 1.25); end
  if nargin < 3, sel = '.'; end
  if ~exist('bench.mat', 'file'), error('hotbench_run: run hotbench_gen first (bench.mat not found in %s)', pwd); end
  S = load('bench.mat');  T = S.T;  R = struct('fo', 0, 'fn', 0, 'do', [], 'dn', []);
  for k = 1:numel(T)
    if isempty(regexp(T(k).name, sel, 'once')), continue; end
    m = T(k).img;
    if strcmp(T(k).kind, 'fp')
      na = nnz(oldfn(m) ~= m);  nb = nnz(newfn(m) ~= m);  R.fo = R.fo + na;  R.fn = R.fn + nb;
      printf('F %-58s %5d | %5d\n', T(k).name, na, nb);
    else
      idx = T(k).idx;  mh = m;  mh(idx) = min(mh(idx) + T(k).ex, 1);  a = oldfn(mh);  b = newfn(mh);
      fa = a(idx) ~= mh(idx);  fb = b(idx) ~= mh(idx);  R.do(end+1) = mean(fa);  R.dn(end+1) = mean(fb);
      printf('D %-58s %4.0f%% | %4.0f%%   repair error %.3f | %.3f\n', T(k).name, 100 * mean(fa), 100 * mean(fb), ...
             mean(abs(a(idx(fa)) - m(idx(fa)))), mean(abs(b(idx(fb)) - m(idx(fb)))));
    end
  end
  printf('TOTAL false fixes %d | %d;  mean share found %.1f%% | %.1f%%\n', R.fo, R.fn, 100 * mean(R.do), 100 * mean(R.dn));
end
