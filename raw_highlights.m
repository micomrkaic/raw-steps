function [m, n] = raw_highlights(m, sat, cfa)
% RAW_HIGHLIGHTS  Estimate what clipped sensor pixels would have read.
%
%   [m, n] = raw_highlights(m, sat, cfa)
%
% m   : Bayer mosaic after white balance (single; any scale)
% sat : true where the sensor pixel was clipped (at or near its white level)
% cfa : colour pattern of the top-left 2x2 pixels, e.g. 'RGGB'
% n   : [clipped pixels raised by the estimate, pixels in fully blown blocks]
%
% A clipped pixel says only "at least this much". After white balance the
% three colours clip at different levels (green first under most light), so in
% a bright area green is often clipped while red and blue still hold detail.
% Cutting all three at green's level, the usual cure for pink highlights,
% throws that detail away, and also cuts bright colours that never clipped.
%
% Instead, each 2x2 block of the pattern (one red, two green, one blue pixel
% at nearly the same place) is taken as one colour, and every clipped value in
% it is replaced by
%       the larger of   what it read   and   the mean of the other two colours
% repeated until nothing changes, because the other colours may be estimates
% too. What this does:
%   - green clipped, red and blue higher: green rises to their mean, so a white
%     cloud keeps its shading instead of going flat (or pink);
%   - a colour clipped whose neighbours are lower (a red lamp, a blue sky):
%     nothing changes, the colour stays as saturated as it was recorded;
%   - everything clipped: all three end at the highest clip level: white;
%   - a value that is just reaching its clip level is not changed, so there is
%     no step between recovered and untouched areas.
% Pixels that were not clipped are never changed.
%
% Limits: "the mean of the other two" assumes the highlight is roughly neutral.
% A strongly coloured area with one colour clipped far beyond its limit (a
% deep orange sunset with red blown) cannot be recovered and stays as clipped.
% Estimates are per 2x2 block, so recovered detail has half the resolution.
% Checked on real frames with simulated overexposure only (see the README).

  rc = [1 1; 1 2; 2 1; 2 2];  cfa = upper(cfa);
  kR = find(cfa == 'R');  kB = find(cfa == 'B');  kG = find(cfa == 'G');
  P = cell(1, 4);  C = cell(1, 4);
  for k = 1:4, P{k} = m(rc(k,1):2:end, rc(k,2):2:end);  C{k} = sat(rc(k,1):2:end, rc(k,2):2:end); end
  blk = find(C{1} | C{2} | C{3} | C{4});            % blocks with anything clipped: usually few
  n = [0 0];
  if isempty(blk), return; end
  v = zeros(numel(blk), 4, 'single');  c = false(numel(blk), 4);
  for k = 1:4, v(:, k) = P{k}(blk);  c(:, k) = C{k}(blk); end
  x = v;
  for it = 1:12                                     % each round halves what is left to settle
    g = (x(:, kG(1)) + x(:, kG(2))) / 2;
    e = (g + x(:, kB)) / 2;                    x(:, kR) = v(:, kR) + c(:, kR) .* max(e - v(:, kR), 0);
    e = (g + x(:, kR)) / 2;                    x(:, kB) = v(:, kB) + c(:, kB) .* max(e - v(:, kB), 0);
    e = (x(:, kR) + x(:, kB)) / 2;
    for q = kG, x(:, q) = v(:, q) + c(:, q) .* max(e - v(:, q), 0); end
  end
  full = all(c, 2);                                 % nothing left to go by: white, at the highest level
  x(full, :) = repmat(max(v(full, :), [], 2), 1, 4);
  n = [nnz(x > v & ~full), 4 * nnz(full)];
  for k = 1:4, P{k}(blk) = x(:, k);  m(rc(k,1):2:end, rc(k,2):2:end) = P{k}; end
end
