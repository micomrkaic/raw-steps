function [m, n] = raw_dehot_edges(m, ratio, ratio2)
% RAW_DEHOT_EDGES  Experimental: raw_dehot.m plus extra tests for hot pixels
% right beside edges. Same call, n has a third count: [test 1, test 2, beside edges].
%
% STATUS: tuned on simulated frames only. On the two real frames it was run on
% (Nikon D610, OM System OM-5) it replaced the same 7 hot pixels as raw_dehot.m
% and nothing more, so there is no real-data evidence yet that the extra 300
% lines and 20 tuned constants earn their place. (raw_dehot.m also replaces 8
% odd pixels in the OM-5's last sensor row, which this version does not reach.)
% Use raw_steps(..., 'hotedges', true) to try it; compare the "Hot pixels" step
% against the default.
%
% What it adds, on simulated frames (hot pixel +0.35 of full scale, lens blur
% 0.7 px): beside a straight edge about 95% found on either side; on the bright
% side of a 17 degree edge 93%, of small discs 39%; on the dark side inside the
% blur zone of a 17 degree edge 35%. The price there: of 12,000 saturating,
% strongly coloured point lights placed right beside edges, about 640 are taken
% for hot pixels (raw_dehot.m is not immune to those either).
%
% A hot pixel is a single sensor site that reads too high. Each pixel is
% compared with its 8 same-colour neighbours (2 pixels away):
%   1. brighter than ratio x the brightest neighbour (dark backgrounds);
%   2. brighter than ratio2 x the brightest neighbour and far above the noise
%      (bright backgrounds, where a hot pixel is nowhere near ratio x);
%   3. beside an edge, test 2 fails because half the neighbours lie across
%      the edge. There the pixel is predicted from the opposite pair of
%      neighbours that agree best: on a straight edge that pair lies on the
%      pixel's own side. Used only for pixels brighter than BOTH sides (on a
%      tight curve or corner an ordinary bright pixel can have its best pair
%      on the dark side, and would otherwise look like a hot dark pixel), and
%      only where the neighbourhood is an edge: two flat levels with the far
%      side in one block; or brightness changing in one direction only; or,
%      for edges at any angle and curved ones, the 3 brightest neighbours
%      agree with each other (the bright side) and the pixel is far above them.
%      A pixel that is NOT brighter than the far side (a dim hot pixel on the
%      dark side) is accepted on other evidence, see dimcheck(): it must be
%      further up the edge than every one of the 8 pixels around it, which an
%      ordinary pixel on an edge never is.
% A candidate that fails the isolation check below gets one more chance, see
% brightcheck(): on the bright side of a sharp or tightly curved edge the
% surrounding pixels look "raised" for purely geometric reasons. There the
% pixel is judged against the bright LEVEL of each colour instead.
% All three also need the pixel to be isolated: the 8 pixels around it (other
% colours) must read what their own surroundings say they should. A lens
% spreads real detail over those pixels: a star or glint raises them, a small
% coloured detail raises some colours and lowers others. A hot pixel leaves
% them alone. "Changed" means by more than ALPHA x the pixel's excess, or by
% less where the noise is low enough for a smaller change to show.
% n = [fixed by test 1, by test 2, by test 3]. ratio2 = 0: test 1 only.
  K_LOCAL = 3;    % test 2: excess over the local median, in local spreads
  C_GAP   = 1;    % test 2: gap to the brightest neighbour / that neighbour's own excess
  K_NOISE = 6;    % tests 2, 3: excess over the prediction, in sensor-noise sigmas
  ALPHA   = 0.05; % the pixels around it may differ by at most this share of the excess,
  A_MIN   = 0.02; % or by Z_ISO noise sigmas if that is less, but never less than A_MIN
  A_DIAG  = 0.03; % (A_DIAG for the 4 diagonal ones: what they should read is less certain)
  Z_ISO   = 3;
  CLIP    = 0.98; % a pixel at or above this reads full scale ("stuck at white"). Real light
  A_CLIP  = 0.03; % that clips a pixel disturbs its surroundings by at least as large a share
  C_GAP2  = 0.10; % as unclipped light, so such pixels get a floor of A_CLIP, and count as
                  % candidates whenever they are C_GAP2 above every neighbour
  T_FIT   = 3;    % test 3: "agrees" = within this many noise sigmas (+ 0.003)
  SEP     = 2;    % test 3: the two sides differ by at least SEP x that tolerance
  BETA    = 0.10; % test 3: extra tolerance when fitting the direct neighbours to an edge,
                  % as a share of the local contrast (not for "raised", not for dim pixels:
                  % with it, faint coloured stars beside an edge were taken for hot pixels)
  FLOOR   = 0.02; % smallest excess worth fixing (2% of full scale)
  n = [0 0 0];  m0 = m;  H = rows(m);               % all tests read the untouched m0
  d8 = [-2 -2 -2 0 0 2 2 2] + [-2 0 2 -2 2 -2 0 2] * H;   % NW N NE W E SW S SE: k and 9-k are opposite
  d4 = [-1 1 0 0] + [0 0 -1 1] * H;                       % direct neighbours
  dg = [-1 - H, -1 + H, 1 - H, 1 + H];                    % diagonal neighbours
  ring = [1 2 3 5 8 7 6 4];                         % the 8 neighbours in order round the pixel
  q1 = [2 1 2 1];  q2 = [5 6 4 3];                  % for opposite pair k (NW-SE, N-S, NE-SW, W-E):
  q3 = [4 3 5 6];  q4 = [7 8 7 8];                  % the two pairs on the lines parallel to it
  sig = [];                                         % noise model, made when first needed
  for i = 1:2
    for j = 1:2
      P  = m0(i:2:end, j:2:end);
      Pp = P([1 1:end end], [1 1:end end]);
      N  = Pp(1:end-2, 2:end-1);  Sd = Pp(3:end, 2:end-1);
      W  = Pp(2:end-1, 1:end-2);  E  = Pp(2:end-1, 3:end);
      p1 = max(N, Sd);  p2 = max(W, E);             % brighter one of each opposite pair
      p3 = max(Pp(1:end-2,1:end-2), Pp(3:end,3:end));  p4 = max(Pp(1:end-2,3:end), Pp(3:end,1:end-2));
      mx = max(max(p1, p2), max(p3, p4));
      strong = P > ratio * mx & (P - mx) > FLOOR;
      cand = strong;
      if ratio2 > 0                                 % cheap pre-filter for tests 2 and 3: brighter
        mn = min(min(p1, p2), min(p3, p4));         % than at least one opposite pair by ratio2
        cand = cand | (P > ratio2 * mn & (P - mn) > FLOOR);
      end
      inner = false(size(P));  inner(3:end-2, 3:end-2) = true;
      inner3 = false(size(P));  inner3(4:end-3, 4:end-3) = true;   % room for dimcheck's window
      hot = strong & ~inner;                        % frame border: no room to check neighbours
      n(1) = n(1) + nnz(hot);  ipk = [];  val = [];  use = [];
      [pr, pc] = find(cand & inner);
      if ~isempty(pr)                               % few pixels: check each one's surroundings
        ip  = sub2ind(size(P), pr, pc);  st = strong(ip);
        lin = (i + 2 * (pr - 1)) + (j + 2 * (pc - 1) - 1) * H;   % position in the mosaic
        pv  = m0(lin);  v = m0(lin + d8);           % candidates x 8 same-colour neighbours
        med = median(v, 2);  vmx = max(v, [], 2);
        exc = pv - med;                             % excess over the prediction
        a = v(:, 1:4);  b = v(:, 8:-1:5);  nr = rows(v);  rr = (1:nr)';   % the 4 opposite pairs
        [dk, k] = min(abs(a - b), [], 2);  ix = rr + (k - 1) * nr;        % the pair that agrees best
        pd = (a(ix) + b(ix)) / 2;                   % its mean: the same-side prediction
        v4 = v(:, [2 4 5 7]);                       % repair with it where N, S, W, E clearly disagree
        dirfix = (max(v4, [], 2) - min(v4, [], 2)) > 3 * dk + 0.01;
        flat = false(size(st));  edge = flat;  dim = flat;  both = flat;  i3 = inner3(ip);
        if ratio2 > 0 && ~all(st)
          if isempty(sig)
            [na, nb] = noise_model(m0);
            sig = @(x) sqrt(na * max(double(x), 0) + nb);
          end
          tol = @(x) T_FIT * sig(x) + 0.003;
          % --- test 2: against all 8 neighbours
          spr  = 1.4826 * median(abs(v - med), 2);  % robust local spread
          both = pv > ratio2 * vmx & (pv - vmx) > FLOOR;    % brighter than every neighbour
          flat = both & exc > K_LOCAL * spr & ...
                 (pv - vmx) > C_GAP * (vmx - med) & exc > K_NOISE * sig(med);
          % --- test 3: against the opposite pair that agrees best
          T = tol(pd);
          % (a) two flat levels: >= 4 neighbours agree with the prediction; the others are
          %     all brighter or all darker, clearly apart, agree with each other, and sit
          %     together (one run of <= 4 places round the pixel, as a straight edge cuts off)
          dev = v - pd;  own = abs(dev) <= T;  oth = ~own;
          vo  = v;  vo(own) = NaN;  omax = max(vo, [], 2);  omin = min(vo, [], 2);
          o   = oth(:, ring);
          two = sum(own, 2) >= 4 & (all(dev > 0 | own, 2) | all(dev < 0 | own, 2)) & ...
                all(own | abs(dev) >= SEP * T, 2) & (omax - omin) <= 2 * tol((omax + omin) / 2) & ...
                sum(o(:, [2:8 1]) & ~o, 2) == 1;
          % (b) brightness changes in one direction only: the lines parallel to the pair are
          %     each constant, and across them there is a real step that runs one way
          g  = @(c) v(rr + (c(k)' - 1) * nr);
          x1 = g(q1);  y1 = g(q2);  x2 = g(q3);  y2 = g(q4);
          tp = @(u) sqrt(2) * T_FIT * sig(u) + 0.003;        % tolerance for a difference of two
          l1 = (x1 + y1) / 2 - pd;  l2 = (x2 + y2) / 2 - pd;
          one = abs(a(ix) - b(ix)) <= tp(pd) & abs(x1 - y1) <= tp((x1 + y1) / 2) & ...
                abs(x2 - y2) <= tp((x2 + y2) / 2) & max(abs(l1), abs(l2)) >= SEP * T & ...
                ~(l1 > T & l2 > T) & ~(l1 < -T & l2 < -T);
          se   = 1.22 * sig(max(pd, med));          % a pair mean is noisier than a median of 8
          % (c) any angle: the 3 brightest neighbours agree (they are the bright side) and
          %     the pixel is far above the brightest of them
          sd   = sort(v, 2, 'descend');
          plat = (sd(:, 1) - sd(:, 3)) <= tp(sd(:, 1)) & (pv - sd(:, 1)) > K_NOISE * sig(sd(:, 1));
          edge = ~st & ~flat & both & (two | one | plat) & (pv - pd) > K_NOISE * se;
          % (d) dim: not brighter than the far side, but well above its own-side pair
          dmax = max(a(ix), b(ix));
          dim  = ~st & ~flat & ~both & inner3(ip) & pv > ratio2 * dmax & (pv - dmax) > FLOOR & ...
                 (pv - pd) > K_NOISE * se;
          if any(dim), di = find(dim);  dim(di) = dimcheck(m0, lin(di), pv(di), pd(di), H, tol); end
          edge = edge | dim;
          % full scale and far above every neighbour: let the isolation check decide, even
          % where the neighbourhood fits none of the patterns above (tight curves, corners)
          flat = flat | (~st & ~edge & both & pv >= CLIP & (pv - vmx) > K_NOISE * sig(vmx) & ...
                         (pv - vmx) > C_GAP2);
          exc(edge) = pv(edge) - pd(edge);
        end
        % above every neighbour by a clear gap, but no test accepts it: brightcheck only
        extra = ratio2 > 0 & ~(st | flat | edge) & both & i3 & (pv - vmx) > C_GAP2;
        keep = st | flat | edge | extra;  isx = extra(keep);
        ip = ip(keep);  lin = lin(keep);  exc = exc(keep);  st = st(keep);
        edge = edge(keep);  pd = pd(keep);  dirfix = dirfix(keep);  dim = dim(keep);
        both = both(keep) | st;  i3 = i3(keep);
        if ~isempty(lin)                            % isolation: are the 8 pixels around it undisturbed?
          if isempty(sig)
            [na, nb] = noise_model(m0);
            sig = @(x) sqrt(na * max(double(x), 0) + nb);
          end
          en = zeros(numel(lin), 1, 'single');  ed = en;  vn = zeros(numel(lin), 1);  vd = vn;
          for q = 1:4                               % mean difference from what each should read
            [dv, ref] = nbdev(m0, lin + d4(q), d8);  en = en + dv / 4;  vn = vn + sig(ref) .^ 2;
            [dv, ref] = nbdev(m0, lin + dg(q), d8);  ed = ed + dv / 4;  vd = vd + sig(ref) .^ 2;
          end
          tn = max(A_MIN  * exc, min(ALPHA * exc, Z_ISO * sqrt(1.2 * vn) / 4));
          td = max(A_DIAG * exc, min(ALPHA * exc, Z_ISO * sqrt(1.2 * vd) / 4));
          cl = m0(lin) >= CLIP;                     % full-scale pixels
          tn(cl) = max(tn(cl), A_CLIP * exc(cl));
          ok = abs(en) < tn & abs(ed) < td;         % neither raised nor lowered
          ok(isx) = false;
          if any(edge)                              % test 3: judge each direct neighbour against
            le = lin(edge);  fit = true(numel(le), 1);          % its own same-side pair instead
            ene = zeros(numel(le), 1, 'single');
            bf  = BETA * ~dim(edge);                % no extra tolerance for dim pixels
            for q = 1:4
              ln = le + d4(q);  vv = m0(ln + d8);  aa = vv(:, 1:4);  bb = vv(:, 8:-1:5);
              [~, kk] = min(abs(aa - bb), [], 2);  ii = (1:rows(aa))' + (kk - 1) * rows(aa);
              pq  = (aa(ii) + bb(ii)) / 2;
              sq  = max(vv, [], 2) - min(vv, [], 2);            % local contrast in its colour
              ene = ene + (m0(ln) - pq) / 4;
              fit = fit & abs(m0(ln) - pq) <= tol(pq) + bf .* sq;    % it must fit an edge of its own
            end
            ok(edge) = ene < ALPHA * exc(edge) & fit;                % and not be raised
          end
          rs = find(~ok & both & i3);               % rejected: far above its colour's bright side?
          if ratio2 > 0 && ~isempty(rs)
            tol = @(x) T_FIT * sig(x) + 0.003;
            [okr, vr] = brightcheck(m0, lin(rs), m0(lin(rs)), H, tol, sig, ratio2, C_GAP2, A_MIN, Z_ISO);
            ok(rs) = okr;  pd(rs(okr)) = vr(okr);  edge(rs(okr)) = true;    % its own repair value
          end
          ipk = ip(ok);  val = pd(ok);  eok = edge(ok);  stk = st(ok);
          use = eok | dirfix(ok);                   % repair from the same-side pair
          lf = find(ok & i3);                       % better beside an edge: from the 8 touching pixels
          if ~isempty(lf)
            tol = @(x) T_FIT * sig(x) + 0.003;
            [okf, vf] = levelfix(m0, lin(lf), H, tol);
            j2 = cumsum(ok);  j2 = j2(lf(okf));      % their places among the accepted pixels
            val(j2) = vf(okf);  use(j2) = true;
          end
          n = n + [nnz(stk), nnz(~stk & ~eok), nnz(eok)];
        end
      end
      if any(hot(:)) || ~isempty(ipk)
        av = (N + Sd + W + E) / 4;                  % mean of the 4 nearest same-colour pixels
        P(hot) = av(hot);
        if ~isempty(ipk)
          P(ipk) = av(ipk);  P(ipk(use)) = val(use);   % beside an edge: the same-side pair
        end
        m(i:2:end, j:2:end) = P;
      end
    end
  end
end

function [ok, val] = brightcheck(m0, lin, pv, H, tol, sig, ratio2, gap, amin, z)
% Hot pixel on the bright side of an edge, where the isolation check fails for
% geometric reasons (on a tight curve the pixels around it read brighter than
% their own neighbours along the edge predict). The pixel must read far above
% the bright LEVEL of its own colour, taken from the 5 x 5 same-colour pixels
% around it. Real light doing that would also lift the surrounding pixels above
% the bright level of THEIR colours, and a level comes from many pixels, so it
% has no such bias. Needed: none of the 8 surrounding pixels is above its
% level, and at least NPL sit right on it, among them the NPL that lie furthest
% toward the bright side (a star lifts pixels onto the level only by chance).
% Refused unless every colour shows a clean two-level edge in the same direction.
% val: repair value. The 4 direct neighbours each sit some way between their
% colour's two levels; the pixel is put the same way between its own.
  KTH = 3;  BAND = 0.15;  NINT = 8;  NOUT = 2;  CMIN = 4;  GMIN = 0.5;  COSMIN = 0.5;   % as in dimcheck
  NPL  = 3;       % surrounding pixels that must sit on their bright level
  CONF = 3;       % ... each confirmed by this many of its own same-colour neighbours
  [dx, dy] = meshgrid(-4:2:4);  ox = dx(:)';  oy = dy(:)';  off = oy + ox * H;
  d8 = [-2 -2 -2 0 0 2 2 2] + [-2 0 2 -2 2 -2 0 2] * H;
  ctr  = [0, -1, -H, -1 - H];
  ring = {[], [-1 1], [-H H], [-1-H, -1+H, 1-H, 1+H]};
  rx = {[], [0 0], [-1 1], [-1 1 -1 1]};  ry = {[], [-1 1], [0 0], [-1 -1 1 1]};      % their (x, y) offsets
  nc = numel(lin);  ok = true(nc, 1);  npl = zeros(nc, 1);  over = false(nc, 1);
  ON = false(nc, 8);  PR = zeros(nc, 8);  qi = 0;  fs = zeros(nc, 1);
  for ph = 1:4
    wv = m0(lin + ctr(ph) + off);  x = ox;  y = oy;
    if ph == 1, wv(:, 13) = [];  x(13) = [];  y(13) = []; end
    s  = sort(wv, 2);  lo = s(:, KTH);  hi = s(:, end - KTH + 1);  C = hi - lo;  mid = (lo + hi) / 2;
    cw = min(max(wv, lo), hi) - mid;
    gx = sum(cw .* x, 2);  gy = sum(cw .* y, 2);    % points toward the bright side
    gn = hypot(gx, gy) ./ max(C * columns(wv), 1e-6);
    tt = max(tol(mid), BAND * C);
    inter = sum(abs(wv - lo) > tt & abs(wv - hi) > tt & wv > lo & wv < hi, 2);
    out   = sum(wv < lo - tt | wv > hi + tt, 2);
    valid = C >= CMIN * tol(mid) & gn >= GMIN & inter <= NINT & out <= NOUT;
    nh = abs(wv - hi) <= tt;  nl = abs(wv - lo) <= tt;          % each level: mean of the pixels near it
    Lh = sum(wv .* nh, 2) ./ max(sum(nh, 2), 1);  Ll = sum(wv .* nl, 2) ./ max(sum(nl, 2), 1);
    if ph == 1
      gpx = gx;  gpy = gy;  gp = hypot(gx, gy);
      exc = pv - Lh;                                % how far above its colour's bright level
      Lh1 = Lh;  Ll1 = Ll;
      ok  = ok & valid & pv > ratio2 * Lh & exc > gap & exc > 6 * sig(Lh);
    else
      cs  = (gx .* gpx + gy .* gpy) ./ max(hypot(gx, gy) .* gp, 1e-9);
      ok  = ok & valid & abs(cs) >= COSMIN;
      top = Lh;  bot = Ll;  top(cs < 0) = Ll(cs < 0);  bot(cs < 0) = Lh(cs < 0);   % the level on the pixel's bright side
      sgn = sign(top - bot);
      thr = max(amin * exc, min(0.05 * exc, z * sig(top)));
      for ir = 1:numel(ring{ph})
        r  = ring{ph}(ir);
        d  = (m0(lin + r) - top) .* sgn;            % above its level (+) or below (-)
        if ph < 4, fs = fs + min(max((m0(lin + r) - bot) ./ (top - bot), 0), 1) / 4; end
        over = over | d > thr;
        on = abs(d) <= thr & sum(abs(m0(lin + r + d8) - top) <= max(tol(top), BAND * abs(top - bot)), 2) >= CONF;
        npl = npl + on;
        qi = qi + 1;  ON(:, qi) = on;  PR(:, qi) = (rx{ph}(ir) * gpx + ry{ph}(ir) * gpy) ./ max(gp, 1e-9);
      end
    end
  end
  ok = ok & ~over & npl >= NPL;
  [~, ord] = sort(PR, 2, 'descend');  rr = (1:nc)';
  for q = 1:NPL, ok = ok & ON(rr + (ord(:, q) - 1) * nc); end
  val = Ll1 + fs .* (Lh1 - Ll1);
end

function [ok, val] = levelfix(m0, lin, H, tol)     % repair value for a hot pixel beside an edge
% The same-colour neighbours are 2 pixels away: too coarse on a sharp or curved
% edge. The 8 touching pixels are 1 to 1.4 away but other colours. Each colour
% has its own two levels either side of the edge (from its 5 x 5 same-colour
% pixels), so a touching pixel can be read as "this far up the edge", from 0 to
% 1. Of the 4 opposite pairs of touching pixels, the pair that agrees best lies
% along the edge: the hot pixel is put that far up between its own two levels.
% ok is false where the colours do not all show a clean two-level edge in the
% same direction (flat areas, texture): the caller keeps its own value there.
  KTH = 3;  BAND = 0.15;  NINT = 8;  NOUT = 2;  CMIN = 4;  GMIN = 0.5;  COSMIN = 0.5;   % as in dimcheck
  [dx, dy] = meshgrid(-4:2:4);  ox = dx(:)';  oy = dy(:)';  off = oy + ox * H;
  ctr  = [0, -1, -H, -1 - H];
  ring = {[], [-1 1], [-H H], [-1-H, 1+H, -1+H, 1-H]};   % N S | W E | NW SE NE SW: opposite pairs adjacent
  nc = numel(lin);  ok = true(nc, 1);  F = zeros(nc, 8);  qi = 0;
  for ph = 1:4
    wv = m0(lin + ctr(ph) + off);  x = ox;  y = oy;
    if ph == 1, wv(:, 13) = [];  x(13) = [];  y(13) = []; end
    s  = sort(wv, 2);  lo = s(:, KTH);  hi = s(:, end - KTH + 1);  C = hi - lo;  mid = (lo + hi) / 2;
    cw = min(max(wv, lo), hi) - mid;
    gx = sum(cw .* x, 2);  gy = sum(cw .* y, 2);
    gn = hypot(gx, gy) ./ max(C * columns(wv), 1e-6);
    tt = max(tol(mid), BAND * C);
    inter = sum(abs(wv - lo) > tt & abs(wv - hi) > tt & wv > lo & wv < hi, 2);
    out   = sum(wv < lo - tt | wv > hi + tt, 2);
    ok = ok & C >= CMIN * tol(mid) & gn >= GMIN & inter <= NINT & out <= NOUT;
    nh = abs(wv - hi) <= tt;  nl = abs(wv - lo) <= tt;          % each level: mean of the pixels near it
    Lh = sum(wv .* nh, 2) ./ max(sum(nh, 2), 1);  Ll = sum(wv .* nl, 2) ./ max(sum(nl, 2), 1);
    if ph == 1
      gpx = gx;  gpy = gy;  gp = hypot(gx, gy);  Lh1 = Lh;  Ll1 = Ll;
    else
      cs = (gx .* gpx + gy .* gpy) ./ max(hypot(gx, gy) .* gp, 1e-9);
      ok = ok & abs(cs) >= COSMIN;
      for r = ring{ph}
        f = (m0(lin + r) - Ll) ./ max(Lh - Ll, 1e-6);  f(cs < 0) = 1 - f(cs < 0);   % cs < 0: runs the other way
        qi = qi + 1;  F(:, qi) = min(max(f, 0), 1);
      end
    end
  end
  a = F(:, [1 3 5 7]);  b = F(:, [2 4 6 8]);        % the 4 opposite pairs
  [~, k] = min(abs(a - b), [], 2);  ix = (1:nc)' + (k - 1) * nc;
  val = Ll1 + (a(ix) + b(ix)) / 2 .* (Lh1 - Ll1);
end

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

function ok = dimcheck(m0, lin, pv, pd, H, tol)    % dim hot pixel on the dark side of an edge?
% Across an edge every colour climbs from one level to the other along the same
% profile. An ordinary pixel is never further up that climb than every one of
% the 8 pixels around it (the edge has to come from somewhere); a hot pixel is.
% Each colour is placed between its own two levels, taken from the 5 x 5
% same-colour pixels around it (9 x 9 sensor pixels), and turned the same way
% as the pixel's colour (a colour may get darker where another gets brighter).
% Refused unless every colour shows a clean two-level edge in the same direction.
  KTH    = 3;     % the two levels: 3rd smallest and 3rd largest of the window
  BAND   = 0.15;  % within this share of the contrast of a level = on that level
  NINT   = 8;     % at most this many window pixels between the levels (the blur zone)
  NOUT   = 2;     % at most this many outside both levels
  CMIN   = 4;     % contrast at least CMIN x the noise tolerance
  GMIN   = 0.5;   % the bright half must sit to one side (rules out lines, texture)
  COSMIN = 0.5;   % edge direction agrees between colours (within 60 degrees)
  MARGIN = 0.25;  % further up the edge than all 8 neighbours by this share of the contrast
  [dx, dy] = meshgrid(-4:2:4);  ox = dx(:)';  oy = dy(:)';  off = oy + ox * H;   % 5 x 5 same-colour pixels
  ctr  = [0, -1, -H, -1 - H];                       % window centres: the pixel, N, W, NW (the 4 colours)
  ring = {[], [-1 1], [-H H], [-1-H, -1+H, 1-H, 1+H]};   % the 8 pixels around it, by colour
  nc = numel(lin);  ok = true(nc, 1);  fmax = -inf(nc, 1);
  for ph = 1:4
    wv = m0(lin + ctr(ph) + off);  x = ox;  y = oy;
    if ph == 1, wv(:, 13) = [];  x(13) = [];  y(13) = []; end        % leave the pixel itself out
    s  = sort(wv, 2);  lo = s(:, KTH);  hi = s(:, end - KTH + 1);  C = hi - lo;  mid = (lo + hi) / 2;
    cw = min(max(wv, lo), hi) - mid;
    gx = sum(cw .* x, 2);  gy = sum(cw .* y, 2);    % points toward the bright side
    gn = hypot(gx, gy) ./ max(C * columns(wv), 1e-6);
    tt = max(tol(mid), BAND * C);
    inter = sum(abs(wv - lo) > tt & abs(wv - hi) > tt & wv > lo & wv < hi, 2);
    out   = sum(wv < lo - tt | wv > hi + tt, 2);
    valid = C >= CMIN * tol(mid) & gn >= GMIN & inter <= NINT & out <= NOUT;
    if ph == 1
      gpx = gx;  gpy = gy;  gp = hypot(gx, gy);
      fp  = (pv - lo) ./ C;                         % how far up the edge the pixel reads
      ok  = ok & valid & (pd - lo) ./ C < 0.5;      % its own side is the dark one
    else
      cs  = (gx .* gpx + gy .* gpy) ./ max(hypot(gx, gy) .* gp, 1e-9);
      ok  = ok & valid & abs(cs) >= COSMIN;
      for r = ring{ph}
        f = (m0(lin + r) - lo) ./ C;  f(cs < 0) = 1 - f(cs < 0);     % cs < 0: this colour runs the other way
        fmax = max(fmax, f);
      end
    end
  end
  ok = ok & fp > fmax + MARGIN;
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
      P = m(i:12:end, j:2:end);                     % every 6th row of each CFA plane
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
