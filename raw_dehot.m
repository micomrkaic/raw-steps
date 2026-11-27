function [m, n] = raw_dehot(m, ratio, ratio2)
% RAW_DEHOT  Replace hot pixels in a Bayer mosaic.
%
%   [m, n] = raw_dehot(m)                 % ratio 3, ratio2 1.25
%   [m, n] = raw_dehot(m, 3, 0)           % first test only
%
% m : mosaic, single, black level subtracted and scaled so that 1 = white level,
%     before white balance. Any 2x2 Bayer pattern: the code never needs to
%     know which site is which colour.
% n : [pixels replaced by test 1, by test 2]
%
% A hot pixel is one sensor site that reads too high. Every pixel is compared
% with its 8 same-colour neighbours, which are 2 pixels away:
%   test 1  brighter than ratio x the brightest of them (and by FLOOR at least).
%           Finds hot pixels on dark backgrounds.
%   test 2  brighter than ratio2 x the brightest of them, far above the sensor
%           noise, and standing clear of the neighbours' own spread. Finds
%           hot pixels on brighter backgrounds, where nothing is 3 x anything.
% Both tests then need the pixel to be isolated: the 8 pixels touching it, which
% are other colours, must read what their own surroundings say they should. A
% lens spreads real detail over those pixels too: a star or glint raises them, a
% small coloured detail raises some and lowers others. A hot pixel leaves them
% alone. "Changed" means by more than ALPHA x the pixel's excess, or by less
% where the noise is low enough for a smaller change to show.
%
% The replacement is the mean of the 4 nearest same-colour pixels, or of the
% opposite pair that agrees best where those 4 clearly disagree (beside an edge).
%
% Checked on two real frames (Nikon D610 at ISO 3200, OM System OM-5 at ISO 400):
% 15 pixels replaced. Seven are plainly hot; eight sit in the OM-5's very last
% sensor row and read like green sites on blue ones. Nothing is left that
% stands 1.25 x and 8 noise sigmas above its neighbours. Known limits, from simulated frames:
%   - hot pixels right beside a sharp edge are often missed: about 60% found
%     just outside the edge's blur zone, 15-90% on its bright side depending
%     on angle and curvature, almost none inside the blur zone on the dark
%     side (see raw_dehot_edges.m, an experimental extension for those);
%   - in the outermost 4 sensor rows and columns only test 1 runs, without
%     the isolation check (there is no room for it);
%   - a tiny, strongly coloured detail that changes only one colour channel
%     (a sharp red point light) cannot be told from a hot pixel;
%   - two hot pixels touching each other are both left alone.

  if nargin < 2 || isempty(ratio),  ratio  = 3;    end
  if nargin < 3 || isempty(ratio2), ratio2 = 1.25; end
  FLOOR   = 0.02;  % smallest excess worth fixing (2% of full scale)
  K_NOISE = 6;     % test 2: excess over the local median, in sensor-noise sigmas
  K_LOCAL = 3;     % test 2: ... and in robust local spreads of the 8 neighbours
  C_GAP   = 1;     % test 2: gap to the brightest neighbour / that neighbour's own excess
  ALPHA   = 0.05;  % touching pixels may differ by this share of the excess at most,
  A_MIN   = 0.02;  % or by Z_ISO noise sigmas if that is less, but never less than A_MIN
  A_DIAG  = 0.03;  % (A_DIAG for the 4 diagonal ones: what they should read is less certain)
  Z_ISO   = 3;
  CLIP    = 0.98;  % a pixel at or above this reads full scale ("stuck at white"): real light
  A_CLIP  = 0.03;  % that clips disturbs its surroundings at least as much, so the floor is
  C_GAP2  = 0.10;  % A_CLIP, and C_GAP2 above every neighbour makes it a candidate

  n = [0 0];  m0 = m;  H = rows(m);                 % all tests read the untouched m0
  d8 = [-2 -2 -2 0 0 2 2 2] + [-2 0 2 -2 2 -2 0 2] * H;   % same-colour neighbours: NW N NE W E SW S SE
  d4 = [-1 1 0 0] + [0 0 -1 1] * H;                       % touching, direct
  dg = [-1 - H, -1 + H, 1 - H, 1 + H];                    % touching, diagonal
  [na, nb] = noise_model(m0);                       % sensor noise: variance = na * level + nb
  sig = @(x) sqrt(na * max(double(x), 0) + nb);

  for i = 1:2                                       % the 4 sites of the 2x2 pattern, one at a time
    for j = 1:2
      P  = m0(i:2:end, j:2:end);                    % one colour plane
      Pp = -Inf(size(P) + 2, 'single');  Pp(2:end-1, 2:end-1) = P;   % outside the frame: no neighbour
      N  = Pp(1:end-2, 2:end-1);  S = Pp(3:end, 2:end-1);
      W  = Pp(2:end-1, 1:end-2);  E = Pp(2:end-1, 3:end);
      mx = max(max(max(N, S), max(W, E)), ...       % brightest of the (up to) 8 neighbours
               max(max(Pp(1:end-2,1:end-2), Pp(1:end-2,3:end)), ...
                   max(Pp(3:end,1:end-2),   Pp(3:end,3:end))));
      strong = P > ratio * mx & (P - mx) > FLOOR;   % test 1
      cand = strong;
      if ratio2 > 0, cand = cand | (P > ratio2 * mx & (P - mx) > FLOOR); end
      inner = false(size(P));  inner(3:end-2, 3:end-2) = true;
      hot = strong & ~inner;                        % frame border: no room to check further
      n(1) = n(1) + nnz(hot);
      k4 = isfinite(N) + isfinite(S) + isfinite(W) + isfinite(E);   % mean of the 4 nearest same-colour
      av = (max(N, 0) + max(S, 0) + max(W, 0) + max(E, 0)) ./ max(k4, 1);   % pixels (fewer at the border)
      P(hot) = av(hot);
      [pr, pc] = find(cand & inner);                % few pixels: look at each one's surroundings
      if ~isempty(pr)
        ip  = sub2ind(size(P), pr, pc);  st = strong(ip);
        lin = (i + 2 * (pr - 1)) + (j + 2 * (pc - 1) - 1) * H;      % position in the mosaic
        pv  = m0(lin);  v = m0(lin + d8);           % candidates x 8 same-colour neighbours
        med = median(v, 2);  vmx = max(v, [], 2);  exc = pv - med;  % excess over the local median
        % test 2: clear of the noise, of the neighbours' spread, and of the brightest neighbour
        spr  = 1.4826 * median(abs(v - med), 2);
        weak = exc > K_NOISE * sig(med) & exc > K_LOCAL * spr & (pv - vmx) > C_GAP * (vmx - med);
        % ... or reads full scale and is far above every neighbour
        full = pv >= CLIP & (pv - vmx) > K_NOISE * sig(vmx) & (pv - vmx) > C_GAP2;
        keep = st | (ratio2 > 0 & (weak | full));
        ip = ip(keep);  lin = lin(keep);  exc = exc(keep);  st = st(keep);  v = v(keep, :);
        ip = ip(:);  lin = lin(:);  exc = exc(:);  st = st(:);       % stay columns when one or none is left
        % isolation: do the 8 touching pixels read what they should?
        en = zeros(numel(lin), 1, 'single');  ed = en;  vn = zeros(numel(lin), 1);  vd = vn;
        for q = 1:4                                 % mean difference, direct and diagonal
          [dv, ref] = nbdev(m0, lin + d4(q), d8);  en = en + dv / 4;  vn = vn + sig(ref) .^ 2;
          [dv, ref] = nbdev(m0, lin + dg(q), d8);  ed = ed + dv / 4;  vd = vd + sig(ref) .^ 2;
        end
        tn = max(A_MIN  * exc, min(ALPHA * exc, Z_ISO * sqrt(1.2 * vn) / 4));
        td = max(A_DIAG * exc, min(ALPHA * exc, Z_ISO * sqrt(1.2 * vd) / 4));
        cl = m0(lin) >= CLIP;  tn(cl) = max(tn(cl), A_CLIP * exc(cl));
        ok = abs(en) < tn & abs(ed) < td;           % neither raised nor lowered
        ip = ip(ok);  v = v(ok, :);  st = st(ok);  ip = ip(:);
        % replacement: the 4 nearest, or the best-agreeing opposite pair where they disagree
        a = v(:, 1:4);  b = v(:, 8:-1:5);           % columns k and 9-k of v are opposite
        [dk, k] = min(abs(a - b), [], 2);  ix = (1:rows(a))' + (k - 1) * rows(a);
        v4  = v(:, [2 4 5 7]);
        dir = (max(v4, [], 2) - min(v4, [], 2)) > 3 * dk + 0.01;
        val = av(ip);  val = val(:);  val(dir) = (a(ix(dir)) + b(ix(dir))) / 2;
        P(ip) = val;
        n = n + [nnz(st), nnz(~st)];
      end
      m(i:2:end, j:2:end) = P;
    end
  end
end

% ======================================================================
function [dv, ref] = nbdev(m0, ln, d8)             % how far is a pixel from what it should read?
% Two estimates from its 8 same-colour neighbours: the nearer of their two
% middle values (a pixel on an edge has 4 neighbours on each side), and the
% mean of the opposite pair that agrees best (the pair along an edge). The
% pixel counts as disturbed only by as much as it differs from BOTH.
  nv = m0(ln);  v = m0(ln + d8);  s = sort(v, 2);
  lo = s(:, 4);  ref = lo;  hi = s(:, 5);
  u = abs(nv - hi) < abs(nv - lo);  ref(u) = hi(u);
  a = v(:, 1:4);  b = v(:, 8:-1:5);
  [~, k] = min(abs(a - b), [], 2);  ix = (1:rows(a))' + (k - 1) * rows(a);
  pq = (a(ix) + b(ix)) / 2;
  u = abs(nv - pq) < abs(nv - ref);  ref(u) = pq(u);
  dv = nv - ref;
end

function [a, b] = noise_model(m)                   % sensor noise: variance = a * level + b
% Sample differences between same-colour neighbours over the whole frame,
% sort the pairs by brightness, cut them into 40 equal groups and take a
% robust variance per group. Photon noise makes variance rise linearly with
% level, so fit that line, leaning on the groups with the least variance:
% groups that sit on edges or texture read too high and are ignored.
  d = [];  l = [];
  for i = 1:2
    for j = 1:2
      P = m(i:12:end, j:2:end);                     % every 6th row of each colour plane
      x = P(:, 1:2:end-1);  y = P(:, 2:2:end);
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
