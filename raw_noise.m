function [a, b] = raw_noise(m)
% RAW_NOISE  Measure the sensor noise of a frame from the frame itself.
%
%   [a, b] = raw_noise(m)          % noise variance at brightness x is a * x + b
%
% m : Bayer mosaic, black level subtracted and scaled so that 1 = white level,
%     before white balance (as raw_dehot takes it).
% a : photon (shot) noise: variance grows in proportion to the light
% b : read noise: the variance left in the dark
%
% Used by raw_dehot (is this pixel further from its neighbours than noise
% explains?) and by raw_develop's noise reduction (how much smoothing does
% this frame need?).
%
% How: sample differences between same-colour neighbours over the whole frame,
% sort the pairs by brightness, cut them into 40 equal groups and take a
% robust variance per group. Photon noise makes variance rise linearly with
% level, so fit that line, leaning on the groups with the least variance:
% groups that sit on edges or texture read too high and are ignored.
%
% Limits: a frame that is fine texture all over has no quiet groups to lean on,
% and its noise comes out too high (by a factor of 1.7 in variance on a sharp
% frame reduced to quarter size). b is only as good as the frame has dark
% areas: without them the line is fitted through brighter levels and its value
% at zero is a guess. Noise is taken to be the same for all four colour sites.
  d = [];  l = [];
  for i = 1:2
    for j = 1:2
      P = m(i:12:end, j:2:end);                     % every 6th row of each colour plane:
      x = P(:, 1:2:end-1);  y = P(:, 2:2:end);      % pairs side by side
      d = [d; abs(x(:) - y(:))];  l = [l; (x(:) + y(:)) / 2];
      P = m(i:2:end, j:12:end);                     % every 6th column: pairs one above the other
      x = P(1:2:end-1, :);  y = P(2:2:end, :);      % (both, so that a turned frame gives the same)
      d = [d; abs(x(:) - y(:))];  l = [l; (x(:) + y(:)) / 2];
    end
  end
  ng = min(40, floor(numel(l) / 50));               % at least 50 pairs per group
  if ng < 3                                         % tiny image: one level
    a = 0;  b = max((1.4826 * median([d; 0]) / sqrt(2)) ^ 2, 1e-8);  return;
  end
  [l, ix] = sort(l);  d = d(ix);
  e  = round(linspace(0, numel(l), ng + 1));
  x  = zeros(ng, 1);  V = zeros(ng, 1);
  for q = 1:ng
    r = e(q)+1:e(q+1);
    x(q) = median(l(r));  V(q) = (1.4826 * median(d(r)) / sqrt(2)) ^ 2;
  end
  x = double(x);  V = double(V);
  use = x < 0.9;  if nnz(use) < 3, use(:) = true; end   % near clipping the noise is cut off
  x = x(use);  V = V(use);  w = ones(size(x));
  for it = 1:12                                     % weighted least squares, re-weighted
    p = ([x ones(size(x))] .* w) \ (V .* w);  a = p(1);  b = p(2);
    if ~(a >= 0), a = 0;  b = sum(w .^ 2 .* V) / sum(w .^ 2); end
    if ~(b >= 0), b = 0;  a = sum(w .^ 2 .* V .* x) / max(sum(w .^ 2 .* x .^ 2), eps); end
    f = a * x + b;
    w = sqrt(0.1 + 0.9 * (V <= f));                 % groups above the line count 10x less
    w(V > 2 * f + 1e-12) = 1e-3;                    % clearly inflated by image detail: ignore
  end
  b = max(b, 1e-8);
end
