function hotbench_gen()
% HOTBENCH_GEN  Build the simulated frames for hotbench_run (about 30 s, writes
% bench.mat, about 450 MB, in the current folder).
%
% Each case is a 1000 x 1000 mosaic (single, 1 = white level) with realistic
% sensor noise. 'fp' cases contain NO hot pixels: every pixel a detector changes
% there is a false fix. They cover noise, discs, rings, thin lines, rectangles,
% wedge tips, text-like bars (each at lens blur 0, 0.4 and 0.7 px), colour edges
% and coloured text, textures, and white, red and blue points of light, plain
% and placed right beside edges. 'det' cases come with positions (idx, at least
% 10 px apart) where hotbench_run adds ex to make hot pixels: flat areas, both
% sides of straight, slanted and curved edges, inside and just outside the blur zone.
%
% These are made-up images. They were useful for finding blunders, and
% misleading whenever they stood in for real photographs: check on real files.
  randn('seed', 7); rand('seed', 7);
  h = 1000; w = 1000; cfa = repmat([0.5 1; 1 0.7], h/2, w/2); [X, Y] = meshgrid(1:w, 1:h);
  sn = @(S, q) min(max(S + sqrt(q^2 * 0.3 * max(S, 0) + 0.002^2) .* randn(size(S)), 0), 1);  nz = @(S) sn(S .* cfa, 0.03);
  T = struct('name', {}, 'kind', {}, 'img', {}, 'idx', {}, 'ex', {});
  function B = bl(L, s)
    if s == 0, B = L; return; end
    r = ceil(3 * s);  g = exp(-(-r:r).^2 / (2 * s^2));  g = g / sum(g);  B = conv2(g, g, L, 'same');
  end
  function fp(name, m), T(end+1) = struct('name', name, 'kind', 'fp', 'img', single(m), 'idx', [], 'ex', 0); end
  function det(name, m, idx, ex)                  % planted pixels are kept at least 10 px apart
    idx = idx(randperm(numel(idx)));  blocked = false(h, w);  keep = false(size(idx));
    for q = 1:numel(idx)
      [r, c] = ind2sub([h w], idx(q));
      if ~blocked(r, c), keep(q) = true;  blocked(max(1, r - 9):min(h, r + 9), max(1, c - 9):min(w, c + 9)) = true; end
    end
    T(end+1) = struct('name', name, 'kind', 'det', 'img', single(m), 'idx', idx(keep)(:), 'ex', ex);
  end
  inb = X > 10 & X < w - 10 & Y > 10 & Y < h - 10;
  % ---------- shapes at 4x resolution, box-averaged (true partial pixel coverage)
  [X4, Y4] = meshgrid(((1:4*w) - 0.5) / 4 + 0.5, ((1:4*h) - 0.5) / 4 + 0.5);  dn = @(A) reshape(mean(mean(reshape(double(A), 4, h, 4, w), 1), 3), h, w);
  ed4 = @(th) dn(mod(floor((X4 * cos(th) + Y4 * sin(th)) / 37), 2));
  cov.e0 = ed4(0);  cov.e17 = ed4(0.3);  cov.e34 = ed4(0.6);
  function M = stamp(M, xa, xb, ya, yb, f)        % draw f(X, Y) inside a bounding box only
    ix = max(1, floor((xa - 0.5) * 4)):min(4*w, ceil((xb - 0.5) * 4) + 1);
    iy = max(1, floor((ya - 0.5) * 4)):min(4*h, ceil((yb - 0.5) * 4) + 1);
    if isempty(ix) || isempty(iy), return; end
    [Xs, Ys] = meshgrid((ix - 0.5) / 4 + 0.5, (iy - 0.5) / 4 + 0.5);
    M(iy, ix) = M(iy, ix) | f(Xs, Ys);
  end
  M = false(4*h, 4*w);
  for q = 1:500, x0 = 20 + rand * (w - 40); y0 = 20 + rand * (h - 40); r = 2 + 10 * rand; M = stamp(M, x0 - r, x0 + r, y0 - r, y0 + r, @(A, B) hypot(A - x0, B - y0) < r); end
  cov.discs = dn(M);
  cov.rings = dn(mod(floor(hypot(X4 - 500, Y4 - 500) / 6), 2));
  M = false(4*h, 4*w);                              % thin line segments, any angle
  for q = 1:1500
    a = rand * pi; x0 = 60 + rand * (w - 120); y0 = 60 + rand * (h - 120); len = 20 + 30 * rand;
    M = stamp(M, x0 - len, x0 + len, y0 - len, y0 + len, @(A, B) abs((A - x0) * sin(a) - (B - y0) * cos(a)) < 0.6 & abs((A - x0) * cos(a) + (B - y0) * sin(a)) < len);
  end
  cov.lines = dn(M);
  M = false(4*h, 4*w);
  for q = 1:400, x0 = rand * (w - 40); y0 = rand * (h - 40); dx = 30 * rand; dy = 30 * rand; M = stamp(M, x0, x0 + dx, y0, y0 + dy, @(A, B) A > x0 & A < x0 + dx & B > y0 & B < y0 + dy); end
  cov.rects = dn(M);
  M = false(4*h, 4*w);                              % thin wedges: sharp tips
  for q = 1:400
    x0 = 40 + rand * (w - 80); y0 = 40 + rand * (h - 80); a = rand * 2 * pi; len = 8 + 20 * rand; ha = 0.05 + 0.25 * rand;
    M = stamp(M, x0 - len, x0 + len, y0 - len, y0 + len, @(A, B) ((A - x0) * cos(a) + (B - y0) * sin(a)) > 0 & ((A - x0) * cos(a) + (B - y0) * sin(a)) < len & ...
              abs(-(A - x0) * sin(a) + (B - y0) * cos(a)) < ((A - x0) * cos(a) + (B - y0) * sin(a)) * tan(ha));
  end
  cov.wedges = dn(M);
  M = false(4*h, 4*w);                              % text-like: many small bars 1-3 px wide
  for q = 1:3000
    x0 = rand * (w - 12); y0 = rand * (h - 12); dx = 1 + 2 * rand + 6 * (rand < 0.5); dy = 1 + 2 * rand + 6 * (rand < 0.5);
    M = stamp(M, x0, x0 + dx, y0, y0 + dy, @(A, B) A > x0 & A < x0 + dx & B > y0 & B < y0 + dy);
  end
  cov.text = dn(M);
  clear X4 Y4 M
  % ---------- false-fix cases
  fp('noise only, dark, heavy', sn(0.1 * cfa, 0.15));  fp('noise only, bright, heavy', sn(0.6 * cfa, 0.15));  fp('noise only, ramp', sn((0.05 + 0.9 * X / w) .* cfa, 0.10));
  lvl = @(c) 0.15 + 0.45 * c;
  for nm = {'discs', 'rings', 'lines', 'rects', 'wedges', 'text'}
    for s = [0 0.4 0.7], fp(sprintf('%s, blur %.1f', nm{1}, s), nz(bl(lvl(cov.(nm{1})), s))); end
  end
  for s = [0.4 0.7], fp(sprintf('edges 17 deg, blur %.1f', s), nz(bl(lvl(cov.e17), s))); end
  fp('text, blur 0.7, heavy noise', sn(bl(lvl(cov.text), 0.7) .* cfa, 0.10));  fp('discs, blur 0.7, heavy noise', sn(bl(lvl(cov.discs), 0.7) .* cfa, 0.10));
  % colour edges: one channel inverts across the edge
  cA = repmat([0.5 1; 1 0.7], h/2, w/2);  cB = repmat([0.9 0.6; 0.6 0.2], h/2, w/2);  cI = repmat([0.2 0.5; 0.5 1.0], h/2, w/2);
  for nm = {'e17', 'discs', 'text', 'wedges'}
    k = bl(cov.(nm{1}), 0.7);  fp(sprintf('colour %s (hue changes)', nm{1}), sn(0.3 * cA .* (1 - k) + 0.55 * cB .* k, 0.03));
    fp(sprintf('colour %s (blue inverts)', nm{1}), sn(0.5 * cI .* (1 - k) + 0.6 * cA .* k, 0.03));
  end
  % small details where the neighbouring colour gets DARKER (red on cyan, blue on yellow)
  cC = repmat([0.25 0.8; 0.8 0.6], h/2, w/2);  cR = repmat([0.9 0.3; 0.3 0.35], h/2, w/2);  cY = repmat([0.6 0.9; 0.9 0.15], h/2, w/2);  cU = repmat([0.3 0.45; 0.45 0.9], h/2, w/2);
  for s7 = [0.5 0.7]
    k = bl(cov.text, s7);  fp(sprintf('colour text %.1f px (red on cyan: green drops)', s7), sn(0.5 * (cC .* (1 - k) + cR .* k), 0.03));
    fp(sprintf('colour text %.1f px (blue on yellow: green drops)', s7), sn(0.5 * (cY .* (1 - k) + cU .* k), 0.03));
  end
  k = bl(cov.text, 0.5);  fp('colour text 0.5 px (hue changes)', sn(0.3 * cA .* (1 - k) + 0.55 * cB .* k, 0.03));
  % un-physical hard-thresholded (jagged) patterns
  fp('jagged rings (no anti-aliasing)', nz(lvl(double(mod(floor(hypot(X - 500, Y - 500) / 6), 2)))));
  fp('jagged 30 deg stripes', nz(lvl(double(mod(floor((X * cos(0.52) + Y * sin(0.52)) / 5), 2)))));
  fp('checkerboard 3 px', nz(lvl(double(mod(floor(X / 3) + floor(Y / 3), 2)))));
  % textures
  t = bl(randn(h, w), 0.7);  t = 0.35 + 0.25 * t / std(t(:));  fp('fine texture', sn(min(max(t, 0.02), 1) .* cfa, 0.03));
  tp = 0.35 * ones(h, w);  tp(301:600, 301:600) = t(301:600, 301:600);  fp('texture patch', sn(min(max(tp, 0.02), 1) .* cfa, 0.03));
  tp(301:600, 301:600) = 0.35 + 3 * (t(301:600, 301:600) - 0.35);  fp('harsh texture patch', sn(min(max(tp, 0.02), 1) .* cfa, 0.03));
  t3 = bl(randn(h, w), 1.0);  t3 = 0.35 + 0.2 * t3 / std(t3(:));  fp('texture 1 px', sn(min(max(t3, 0.02), 1) .* cfa, 0.03));
  t2 = bl(randn(h, w), 2.0);  t2 = t2 / std(t2(:));  fp('texture 2 px', sn(min(max(0.35 + 0.2 * t2, 0.02), 1) .* cfa, 0.03));
  k = bl(cov.e17, 0.7);  fp('edges with texture on the bright side', sn((0.15 + k .* (0.45 + 0.12 * t2)) .* cfa, 0.03));
  % stars: anywhere, and faint ones placed right beside edges on the dark side
  function L = stars(sx, sy, pk, ps, col)
    L = zeros(h, w);  ch = [1 2; 2 3];
    for q = 1:numel(sx)
      xr = max(1, round(sx(q)) - 5):min(w, round(sx(q)) + 5);  yr = max(1, round(sy(q)) - 5):min(h, round(sy(q)) + 5);
      g = pk(q) * exp(-((X(yr, xr) - sx(q)).^2 + (Y(yr, xr) - sy(q)).^2) / (2 * ps^2));
      for i = 1:2, for j = 1:2
        yi = yr(mod(yr, 2) == mod(i, 2));  xi = xr(mod(xr, 2) == mod(j, 2));
        L(yi, xi) = L(yi, xi) + g(mod(yr, 2) == mod(i, 2), mod(xr, 2) == mod(j, 2)) * col(ch(i, j));
      end, end
    end
  end
  for col = {[0.5 1 0.7], [1 0.25 0.08], [0.15 0.3 1]; 'white', 'red', 'blue'}
    for ps = [0.5 0.7]
      sx = 10 + rand(1500, 1) * (w - 20);  sy = 10 + rand(1500, 1) * (h - 20);  pk = 0.2 + 1.3 * rand(1500, 1);
      L = stars(sx, sy, pk, ps, col{1});
      fp(sprintf('%s stars %.1f px', col{2}, ps), sn(0.1 * cfa + L, 0.03));
      fp(sprintf('%s stars %.1f px over edges', col{2}, ps), sn(bl(lvl(cov.e17), ps) .* cfa + L, 0.03));
      for nm = {'e17', 'discs'}
        kk = bl(cov.(nm{1}), ps);  near = find(kk > 0.01 & kk < 0.5 & inb);  pick = near(randperm(numel(near), 1500));  [py, px] = ind2sub([h w], pick);
        L = stars(px + rand(1500, 1) - 0.5, py + rand(1500, 1) - 0.5, 0.08 + 0.5 * rand(1500, 1), ps, col{1});
        fp(sprintf('%s faint stars %.1f px on the dark side of %s', col{2}, ps, nm{1}), sn(lvl(kk) .* cfa + L, 0.03));
      end
    end
  end
  % bright coloured point lights that saturate, right beside edges
  for col = {[1 0.25 0.08], [0.15 0.3 1]; 'red', 'blue'}
    for ps = [0.5 0.7]
      for nm = {'e17', 'discs'}
        kk = bl(cov.(nm{1}), ps);  near = find(kk > 0.01 & kk < 0.5 & inb);  pick = near(randperm(numel(near), 1500));  [py, px] = ind2sub([h w], pick);
        L = stars(px + rand(1500, 1) - 0.5, py + rand(1500, 1) - 0.5, 0.8 + 2.2 * rand(1500, 1), ps, col{1});
        fp(sprintf('%s saturating stars %.1f px on the dark side of %s', col{2}, ps, nm{1}), sn(lvl(kk) .* cfa + L, 0.03));
      end
    end
  end
  % ---------- detection cases
  idx = find(inb);
  det('flat, level 0.1', sn(0.1 * cfa, 0.03), idx, 0.35);  det('flat, level 0.6', sn(0.6 * cfa, 0.03), idx, 0.35);
  for nm = {'e0', 'e17', 'e34', 'rings', 'discs'}
    for s = [0.4 0.7]
      k = bl(cov.(nm{1}), s);  img = nz(lvl(k));
      zone = @(a, b) find(k > a & k <= b & inb);  sub = @(z) z;
      d1 = sub(zone(0.02, 0.5));  d0 = [];
      % dark side, further out: within 3 px of a pixel that is in the blur zone, but itself on the dark plateau
      nearz = conv2(double(k > 0.02), ones(7), 'same') > 0 & k <= 0.02 & inb;  d0 = sub(find(nearz));
      b1 = sub(zone(0.5, 0.98));
      det(sprintf('%s blur %.1f: dark side, in the blur zone, +0.35', nm{1}, s), img, d1, 0.35);
      det(sprintf('%s blur %.1f: dark side, just outside it, +0.35', nm{1}, s), img, d0, 0.35);
      det(sprintf('%s blur %.1f: bright side, +0.35', nm{1}, s), img, b1, 0.35);
      if s == 0.7 && any(strcmp(nm{1}, {'e17', 'discs'}))
        det(sprintf('%s blur %.1f: dark side, in the blur zone, +0.2', nm{1}, s), img, d1, 0.2);
        det(sprintf('%s blur %.1f: dark side, in the blur zone, +0.5', nm{1}, s), img, d1, 0.5);
        det(sprintf('%s blur %.1f: dark side, just outside it, +0.2', nm{1}, s), img, d0, 0.2);
        det(sprintf('%s blur %.1f: dark side, stuck at white', nm{1}, s), img, [d1; d0], 1);
      end
    end
  end
  k = bl(cov.e17, 0.7);  img = sn(0.5 * cI .* (1 - k) + 0.6 * cA .* k, 0.03);  z = find(k > 0.02 & k < 0.98 & inb);
  det('colour edge (blue inverts), blur zone, +0.35', img, z, 0.35);
  save('-binary', 'bench.mat', 'T');
  printf('%d cases saved\n', numel(T));
end
