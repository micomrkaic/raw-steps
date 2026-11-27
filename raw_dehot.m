function [m, n, noise] = raw_dehot(m, ratio, ratio2)
% RAW_DEHOT  Replace hot pixels in a Bayer mosaic.
%
%   [m, n] = raw_dehot(m)                 % ratio 3, ratio2 1.25
%   [m, n] = raw_dehot(m, 3, 0)           % first test only
%
% m : mosaic, single, black level subtracted and scaled so that 1 = white level,
%     before white balance. Any 2x2 Bayer pattern: the code never needs to
%     know which site is which colour.
% n : [pixels replaced by test 1, by test 2]
% noise : [a b], the sensor noise measured on the way (variance = a * level
%     + b, see raw_noise.m), for whoever needs it next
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
%     side (see experimental/raw_dehot_edges.m, an extension for those);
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
  [na, nb] = raw_noise(m0);                         % sensor noise: variance = na * level + nb
  sig = @(x) sqrt(na * max(double(x), 0) + nb);  noise = [na nb];

  for i = 1:2                                       % the 4 sites of the 2x2 pattern, one at a time
    for j = 1:2
      P  = m0(i:2:end, j:2:end);                    % one colour plane
      hp = rows(P);  wp = columns(P);
      Pp = -Inf(hp + 2, wp + 2, 'single');  Pp(2:end-1, 2:end-1) = P;   % outside the frame: no neighbour
      mx = max(max(max(Pp(1:end-2, 2:end-1), Pp(3:end, 2:end-1)), ...   % brightest of the (up to) 8 neighbours
                   max(Pp(2:end-1, 1:end-2), Pp(2:end-1, 3:end))), ...
               max(max(Pp(1:end-2,1:end-2), Pp(1:end-2,3:end)), ...
                   max(Pp(3:end,1:end-2),   Pp(3:end,3:end))));
      % Candidates first, with the weaker ratio: there are few, and everything
      % else is worked out for them only.
      if ratio2 > 0, rmin = min(ratio, ratio2); else, rmin = ratio; end
      ic = find((P - mx) > FLOOR & P > rmin * mx);
      st = P(ic) > ratio * mx(ic);                  % test 1
      if ~(ratio2 > 0), ic = ic(st);  st = st(st); end
      clear mx;
      [cr, cc] = ind2sub([hp wp], ic);
      q  = (cr + 1) + cc * (hp + 2);                % the same pixels in the padded plane
      nb4 = [Pp(q - 1), Pp(q + 1), Pp(q - (hp + 2)), Pp(q + (hp + 2))];   % N S W E; -Inf outside the frame
      nb4 = reshape(nb4, numel(ic), 4);
      av = sum(max(nb4, 0), 2) ./ max(sum(isfinite(nb4), 2), 1);   % mean of the 4 nearest same-colour pixels (fewer at the border)
      inn = cr >= 3 & cr <= hp - 2 & cc >= 3 & cc <= wp - 2;
      hot = st & ~inn;                              % frame border: no room to check further
      n(1) = n(1) + nnz(hot);
      P(ic(hot)) = av(hot);
      ip = ic(inn);  pr = cr(inn);  pc = cc(inn);  strong = st(inn);  av = av(inn);
      if ~isempty(pr)                               % look at each candidate's surroundings
        st  = strong;
        lin = (i + 2 * (pr - 1)) + (j + 2 * (pc - 1) - 1) * H;      % position in the mosaic
        pv  = m0(lin);  v = m0(lin + d8);           % candidates x 8 same-colour neighbours
        med = median(v, 2);  vmx = max(v, [], 2);  exc = pv - med;  % excess over the local median
        % test 2: clear of the noise, of the neighbours' spread, and of the brightest neighbour
        spr  = 1.4826 * median(abs(v - med), 2);
        weak = exc > K_NOISE * sig(med) & exc > K_LOCAL * spr & (pv - vmx) > C_GAP * (vmx - med);
        % ... or reads full scale and is far above every neighbour
        full = pv >= CLIP & (pv - vmx) > K_NOISE * sig(vmx) & (pv - vmx) > C_GAP2;
        keep = st | (ratio2 > 0 & (weak | full));
        ip = ip(keep);  lin = lin(keep);  exc = exc(keep);  st = st(keep);  v = v(keep, :);  av = av(keep);
        ip = ip(:);  lin = lin(:);  exc = exc(:);  st = st(:);  av = av(:);   % stay columns when one or none is left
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
        ip = ip(ok);  v = v(ok, :);  st = st(ok);  ip = ip(:);  av = av(ok);
        % replacement: the 4 nearest, or the best-agreeing opposite pair where they disagree
        a = v(:, 1:4);  b = v(:, 8:-1:5);           % columns k and 9-k of v are opposite
        [dk, k] = min(abs(a - b), [], 2);  ix = (1:rows(a))' + (k - 1) * rows(a);
        v4  = v(:, [2 4 5 7]);
        dir = (max(v4, [], 2) - min(v4, [], 2)) > 3 * dk + 0.01;
        val = av(:);  val(dir) = (a(ix(dir)) + b(ix(dir))) / 2;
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
