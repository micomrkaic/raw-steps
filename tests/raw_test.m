function ok = raw_test()
% RAW_TEST  Regression test for raw_read, raw_dehot, raw_develop and raw_steps.
%
%   cd tests; raw_test          % prints one line per check, returns true if all pass
%
% Uses the real files in ../samples if they are there (AAA_2641.NEF from a
% Nikon D610, PB200163.ORF from an OM System OM-5); everything else is made up
% on the spot. Takes about two minutes.

  here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..'));  p0 = path();
  ws = warning();  warning('off', 'all');  od = pwd;
  tmp = tempname();  mkdir(tmp);  cd(tmp);
  nfail = 0;
  function check(name, cond, extra)
    if nargin < 3, extra = ''; end
    if cond, printf('  ok    %s\n', name); else, printf('  FAIL  %s  %s\n', name, extra);  nfail = nfail + 1; end
  end
  function msg = err_of(f)                          % the error message f() ends with, '' if none
    msg = '';  try, evalc('f();'); catch e, msg = e.message; end
  end
  unwind_protect
    % ------------------------------------------------------------ hot pixels
    printf('raw_dehot on made-up frames\n');
    randn('seed', 3);  rand('seed', 3);  h = 600;  w = 800;
    cfa = repmat([0.5 1; 1 0.7], h/2, w/2);  noisy = @(S) single(max(S + sqrt(0.0003 * max(S, 0) + 4e-6) .* randn(size(S)), 0));
    m = noisy(0.3 * cfa);  [r, c] = ndgrid(15:20:h-10, 15:20:w-10);  idx = sub2ind([h w], r(:), c(:));
    mh = m;  mh(idx) = min(mh(idx) + 0.3, 1);  [a, n] = raw_dehot(mh);
    check(sprintf('flat frame: %d planted hot pixels found', numel(idx)), mean(a(idx) ~= mh(idx)) > 0.97, sprintf('%.0f%%', 100 * mean(a(idx) ~= mh(idx))));
    check('  nothing else changed', nnz(a ~= mh) == nnz(a(idx) ~= mh(idx)));
    fx = idx(a(idx) ~= mh(idx));  er = mean(abs(a(fx) - m(fx)));     % the frame's own noise is about 0.01
    check('  repaired to the level of the noise (planted excess 0.3)', er < 0.015, sprintf('%.3f', er));
    [a, n] = raw_dehot(noisy(0.3 * cfa));  check('noise alone: nothing changed', sum(n) == 0);
    [X, Y] = meshgrid(1:w, 1:h);  L = zeros(h, w);
    for q = 1:numel(idx), [y0, x0] = ind2sub([h w], idx(q));  x0 = x0 + rand - 0.5;  y0 = y0 + rand - 0.5;
      rr = round(y0) + (-4:4);  cc = round(x0) + (-4:4);  L(rr, cc) = L(rr, cc) + (0.2 + rand) * exp(-((X(rr, cc) - x0).^2 + (Y(rr, cc) - y0).^2) / (2 * 0.7^2)); end
    ms = noisy((0.1 + L) .* cfa);  [a, n] = raw_dehot(ms);
    check(sprintf('%d white points of light through a lens: none removed', numel(idx)), nnz(a ~= ms) == 0, sprintf('%d changed', nnz(a ~= ms)));
    mb = noisy(0.2 * cfa);  mb([1, h * w, h * 300 + 1, 400]) = 0.9;  [a, n] = raw_dehot(mb);
    check('hot pixels in corners and on the frame border found', nnz(a ~= mb) == 4);
    mg = noisy(0.5 * cfa);  mg(idx) = mg(idx) + 0.2;                 % 1.4 to 1.8 x the background: test 2 only
    [a, n] = raw_dehot(mg);  [a0, n0] = raw_dehot(mg, 3, 0);
    check('hot pixels on a bright background: found by the second test, not by the first alone', n(2) > 0.9 * numel(idx) && sum(n0) == 0, sprintf('%d of %d, first test alone %d', n(2), numel(idx), sum(n0)));
    mt = noisy(0.1 * cfa);  mt(idx) = mt(idx) + 0.5;  [a, n] = raw_dehot(mt, 3, 0);  check('first test only: bright ones on a dark frame found', sum(n) > 0.97 * numel(idx));
    [a, n] = raw_dehot(zeros(40, 60, 'single'));  check('black frame, tiny frame', sum(n) == 0 && isequal(size(raw_dehot(ones(2, 2, 'single'))), [2 2]));
    addpath(fullfile(here, '..', 'experimental'));
    [a, n3] = raw_dehot_edges(mh, 3, 1.25);  check('experimental/raw_dehot_edges finds them too', mean(a(idx) ~= mh(idx)) > 0.97 && numel(n3) == 3);

    % -------------------------------------------------- pipeline, TIFF input
    printf('raw_steps on a made-up mosaic (TIFF input)\n');
    [X, Y] = meshgrid(single(1:w), single(1:h));
    R = 0.3 + 0.2 * sin(X / 50);  G = 0.4 + 0.2 * cos(Y / 40);  B = 0.2 + 0.1 * sin((X + Y) / 70);
    t = zeros(h, w, 'single');  t(1:2:end, 1:2:end) = R(1:2:end, 1:2:end);  t(1:2:end, 2:2:end) = G(1:2:end, 2:2:end);
    t(2:2:end, 1:2:end) = G(2:2:end, 1:2:end);  t(2:2:end, 2:2:end) = B(2:2:end, 2:2:end);  t(301, 401) = 1;
    imwrite(uint16(t * 16383), 'syn.tif');
    A = {'syn.tif', 'cfa', 'RGGB', 'bl', 0, 'wl', 16383, 'M', [1.6 -0.4 -0.2; -0.2 1.5 -0.3; 0 -0.5 1.5]};
    [o, S] = evalc_quiet(@() raw_steps(A{:}, 'mode', 'none'));
    check('half-size run: 16 steps, 300 x 400 output', numel(S) == 16 && isequal(size(o), [300 400 3]));
    what = @(S, name) S(strcmp({S.name}, name)).what;                 % a step's caption, by its name
    check('  the planted hot pixel is reported', ~isempty(strfind(what(S, 'Hot pixels'), '(1 fixed')));
    check('  previews and detail crops are 8-bit images', all(arrayfun(@(s) isa(s.img, 'uint8') && isa(s.crop, 'uint8'), S)));
    [o, S] = evalc_quiet(@() raw_steps(A{:}, 'mode', 'none', 'demosaic', 'bilinear', 'ev', 1));
    check('bilinear run: 600 x 800 output', isequal(size(o), [600 800 3]));
    [o, S] = evalc_quiet(@() raw_steps(A{:}, 'mode', 'html', 'open', false));
    check('html mode writes the page and 32 images', exist('syn_steps/index.html', 'file') == 2 && numel(dir('syn_steps/*.png')) == 32);
    [o, S] = evalc_quiet(@() raw_steps(A{:}, 'mode', 'none', 'roi', [101 201 100 150]));
    check('roi: 1:1 crops, no detail crop', isequal(size(S(1).img), [100 150]) && isempty(S(1).crop));
    f = fopen('id.cube', 'w');  N = 9;  fprintf(f, 'LUT_3D_SIZE %d\n', N);
    for b = 0:N-1, for g = 0:N-1, for r = 0:N-1, fprintf(f, '%f %f %f\n', r / (N-1), g / (N-1), b / (N-1)); end, end, end
    fclose(f);
    [o1, S] = evalc_quiet(@() raw_steps(A{:}, 'mode', 'none', 'contrast', 0));
    [o2, S] = evalc_quiet(@() raw_steps(A{:}, 'mode', 'none', 'lut', 'id.cube'));
    check('identity film LUT changes nothing (1 level at most)', numel(S) == 17 && max(abs(double(o1(:)) - double(o2(:)))) <= 1);
    o3 = raw_develop(A{:}, 'demosaic', 'half', 'lut', 'id.cube', 'lutinterp', 'tetrahedral');
    check('  with tetrahedral interpolation too', max(abs(double(o1(:)) - double(o3(:)))) <= 1);
    wl = fullfile(here, 'luts', 'warm_print.cube');
    w1 = double(raw_develop(A{:}, 'demosaic', 'half', 'lut', wl));  w2 = double(raw_develop(A{:}, 'demosaic', 'half', 'lut', wl, 'lutinterp', 'tetrahedral'));
    check(sprintf('  on a real look the two ways agree closely but not exactly (%.2f levels on average, %d at most)', mean(abs(w1 - w2)(:)), max(abs(w1 - w2)(:))), ...
          mean(abs(w1 - w2)(:)) < 1 && max(abs(w1 - w2)(:)) < 12 && ~isequal(w1, w2) && mean(abs(w1 - double(o1))(:)) > 3);
    check('  unknown interpolation is refused', ~isempty(strfind(err_of(@() raw_develop(A{:}, 'lut', 'id.cube', 'lutinterp', 'cubic')), '''lutinterp'' must be')));
    path(p0);                                                     % as a user has it: experimental/ not on the path
    [o, S] = evalc_quiet(@() raw_steps(A{:}, 'mode', 'none', 'hotedges', true));
    check('hotedges option finds experimental/raw_dehot_edges.m by itself and reports three counts', ~isempty(strfind(what(S, 'Hot pixels'), 'beside edges')));
    % raw_develop: the same image without the previews
    [d1, I1] = raw_develop(A{:}, 'demosaic', 'half');  [o1h, S] = evalc_quiet(@() raw_steps(A{:}, 'mode', 'none'));
    check('raw_develop gives the same image as raw_steps for the same options', isequal(d1, o1h));
    d2 = raw_develop(A{:});  check('raw_develop defaults to full size', isequal(size(d2), [600 800 3]));
    check('  info records what was used', isequal(I1.size, [300 400]) && strcmp(I1.cfa, 'RGGB') && numel(I1.steps) == 16 && sum(I1.hot) == 1);
    d3 = raw_develop(A{:}, 'demosaic', 'half', 'lut', 'id.cube', 'save', 'o.png');
    check('  save writes the image it returns', isequal(imread('o.png'), d3));
    evalc('raw_develop(A{:}, ''demosaic'', ''half'');');
    check('  no output asked for: writes <name>.jpg', exist('syn.jpg', 'file') == 2);
    check('  bad save extension is refused before developing', ~isempty(strfind(err_of(@() raw_develop(A{:}, 'save', 'o.bmp')), 'must end in')));
    check('  display options belong to raw_steps', ~isempty(strfind(err_of(@() raw_develop(A{:}, 'mode', 'grid')), 'unknown option')));
    % 16 bits, and what the saved file says about itself
    [d16, I16] = raw_develop(A{:}, 'demosaic', 'half', 'bits', 16, 'save', 'o16.tif');  evalc('raw_develop(A{:}, ''demosaic'', ''half'', ''bits'', 16, ''save'', ''o16.png'');');
    check('16 bits: same picture, finer steps', isa(d16, 'uint16') && max(abs(double(d16(:)) / 257 - double(d1(:)))) <= 0.51 && numel(unique(d16(:))) > 2000);
    check('  16-bit TIFF and PNG read back exactly', isequal(imread('o16.tif'), d16) && isequal(imread('o16.png'), d16));
    fid = fopen('o16.png');  by = fread(fid, 80, 'uint8=>char')';  fclose(fid);
    check('  a PNG says its colours are sRGB', ~isempty(strfind(by, 'sRGB')) && ~isempty(strfind(by, 'gAMA')) && ~isempty(strfind(I16.tagged, 'sRGB')));
    evalc('raw_develop(A{:}, ''demosaic'', ''half'', ''bits'', 16);');
    check('  no output asked for with 16 bits: writes <name>.tif', exist('syn.tif', 'file') == 2 && isa(imread('syn.tif'), 'uint16') && size(imread('syn.tif'), 3) == 3);
    imwrite(uint16(t * 16383), 'syn.tif');                        % (the mosaic again: the line above wrote over it)
    check('  16 bits into a JPEG is refused; so is 12 bits', ~isempty(strfind(err_of(@() raw_develop(A{:}, 'bits', 16, 'save', 'o.jpg')), 'JPEG holds 8')) && ...
          ~isempty(strfind(err_of(@() raw_develop(A{:}, 'bits', 12)), '''bits'' must be')));
    % batch
    mkdir('b');  copyfile('syn.tif', 'b/one.tif');  copyfile('syn.tif', 'b/two.tif');  copyfile('id.cube', 'b/zzz.tif');
    B = A(2:end);  Rb = evalc_quiet(@() raw_batch('b/*.tif', 'bo', B{:}, 'demosaic', 'half', 'format', 'png'));
    check('raw_batch: two files developed, the unreadable one reported, the run not stopped', isequal({Rb.status}, {'ok', 'ok', 'failed'}) && ...
          isequal(imread('bo/one.png'), d1) && exist('bo/two.png', 'file') == 2 && ~isempty(Rb(3).error) && isempty(Rb(3).saved));
    Rb = evalc_quiet(@() raw_batch('b/*.tif', 'bo', B{:}, 'demosaic', 'half', 'format', 'png', 'overwrite', false));
    check('  overwrite off: what is there is skipped', isequal({Rb.status}, {'skipped', 'skipped', 'failed'}));
    Rb = evalc_quiet(@() raw_batch({'b/one.tif', 'syn.tif', 'b/two.tif'}, '', B{:}, 'demosaic', 'half', 'bits', 16));
    check('  a list of files; default folder "developed" beside the first; 16 bits gives TIFFs', isequal({Rb.status}, {'ok', 'ok', 'ok'}) && ...
          exist('b/developed/one.tif', 'file') == 2 && exist('b/developed/syn.tif', 'file') == 2 && isa(imread('b/developed/two.tif'), 'uint16'));
    check('  a wrong option stops the run at the first file', ~isempty(strfind(err_of(@() raw_batch('b/*.tif', 'bo', B{:}, 'colour', 3)), 'unknown option')) && ...
          ~isempty(strfind(err_of(@() raw_batch('b/*.nef')), 'no raw files found')));
    % demosaic modes, on a sharp grey pattern whose true image is known
    zp = single(0.5 + 0.4 * cos((X .^ 2 + Y .^ 2) / 900));  imwrite(uint16(zp * 16383), 'zp.tif');
    Z = {'zp.tif', 'cfa', 'RGGB', 'bl', 0, 'wl', 16383, 'M', eye(3), 'wb', [1 1 1], 'hot', 0, 'nr', [0 0], ...
         'sharpen', [0 1], 'contrast', 0, 'expose', 'sensor'};
    tru = 255 * (double(zp) .* (double(zp) > 0.0031308)) .^ (1 / 2.4) * 1.055 - 0.055 * 255;   % sRGB encoding
    er = @(x) sqrt(mean((mean(double(x(9:end-8, 9:end-8, :)), 3) - tru(9:end-8, 9:end-8))(:) .^ 2));
    ze = raw_develop(Z{:});  zb = raw_develop(Z{:}, 'demosaic', 'bilinear');  zh = raw_develop(Z{:}, 'demosaic', 'half');
    check('demosaic: edge is the default and gives a full-size image', isequal(size(ze), [600 800 3]) && isequal(size(zh), [300 400 3]));
    check(sprintf('demosaic: on sharp detail edge is far closer to the truth than bilinear (error %.1f vs %.1f levels)', er(ze), er(zb)), er(ze) < 0.5 * er(zb));
    sat = @(x) mean(max(double(x), [], 3)(:) - min(double(x), [], 3)(:));
    check(sprintf('demosaic: a grey subject stays grey (false colour %.1f vs %.1f levels)', sat(ze), sat(zb)), sat(ze) < 0.5 * sat(zb));
    imwrite(uint16(zp(2:end-1, :) * 16383), 'zq.tif');  zg = raw_develop('zq.tif', Z{2:end}, 'cfa', 'GBRG');
    check('demosaic: other colour patterns work (GBRG)', isequal(size(zg), [598 800 3]) && sat(zg) < 0.5 * sat(zb));
    [o, S] = evalc_quiet(@() raw_steps(A{:}, 'mode', 'none', 'demosaic', 'edge'));
    check('raw_steps with edge demosaic: full-size output, detail crop at full size', isequal(size(o), [600 800 3]) && isequal(size(S(end).crop), [256 384 3]) && ~isempty(strfind(what(S, 'Demosaic'), 'Edge-directed')));
    % highlights
    hm = single([1.3 1.0 1.0 1.5;  1.0 1.6 0.4 0.3;  2.0 1.0 1.0 1.5;  1.2 0.7 0.7 0.9]);   % four spots: R G G B after white balance
    hs = logical([0 1 1 0;  1 0 0 0;  1 1 1 1;  0 0 0 0]);                                   % which of them clipped
    hm = reshape(permute(reshape(hm', 2, 2, 4), [2 1 3]), 2, 8);  hs = reshape(permute(reshape(hs', 2, 2, 4), [2 1 3]), 2, 8);   % four 2x2 blocks side by side
    [hr, hn] = raw_highlights(hm, hs, 'RGGB');  blk = @(k) reshape(hr(:, 2*k-1:2*k)', 1, 4);
    check('raw_highlights: clipped green rises to the mean of red and blue', max(abs(blk(1) - [1.3 1.4 1.4 1.5])) < 1e-3, mat2str(blk(1), 4));
    check('  a clipped colour above its neighbours stays (a red lamp stays red)', isequal(blk(2), single([1.0 1.6 0.4 0.3])));
    check('  everything clipped: white, at the highest level', isequal(blk(3), single([2 2 2 2])));
    check('  unclipped pixels are never changed; counts reported', isequal(blk(4), single([1.2 0.7 0.7 0.9])) && isequal(hr(~hs), hm(~hs)) && isequal(hn, [2 4]), mat2str(hn));
    gw = [2 1 1.5];  ramp = repmat(linspace(0.05, 2.4, w), h, 1);  hz = zeros(h, w);                % a grey ramp, 2.4 x overexposed at the end
    hz(1:2:end, 1:2:end) = ramp(1:2:end, 1:2:end) / gw(1);  hz(1:2:end, 2:2:end) = ramp(1:2:end, 2:2:end);
    hz(2:2:end, 1:2:end) = ramp(2:2:end, 1:2:end);  hz(2:2:end, 2:2:end) = ramp(2:2:end, 2:2:end) / gw(3);
    imwrite(uint16(round(min(hz, 1) * 60000)), 'hl.tif');
    Hl = {'hl.tif', 'cfa', 'RGGB', 'bl', 0, 'wl', 60000, 'M', eye(3), 'wb', gw, 'hot', 0, 'nr', 0, 'sharpen', [0 1], 'contrast', 0, 'demosaic', 'half', 'expose', 'sensor'};
    [hv, Ih] = raw_develop(Hl{:});  hc = raw_develop(Hl{:}, 'highlights', 'clip');  pr = @(x) squeeze(mean(double(x(100:200, :, :)), 1));
    tint = @(x) max(max(pr(x), [], 2) - min(pr(x), [], 2));  top = @(x) numel(unique(round(mean(pr(x)(170:end, :), 2))));
    check(sprintf('highlights: an overexposed grey ramp stays grey (tint %.1f levels)', tint(hv)), tint(hv) < 3);
    check(sprintf('  and keeps rising where plain clipping goes flat (%d shades in the upper part, clipping %d)', top(hv), top(hc)), top(hv) > 3 * top(hc) && all(diff(mean(pr(hv), 2)) > -0.5));
    hz = repmat([0.7 0.9; 0.9 0.2], h / 2, w / 2);  hz(1:100, :) = 1;  imwrite(uint16(round(hz * 60000)), 'hl.tif');   % bright orange, not clipped, under a blown strip
    lin = @(x) ((double(x) / 255 + 0.055) / 1.055) .^ 2.4;  hue = @(x) (lin(x(200, 200, 1)) - lin(x(200, 200, 3))) / (lin(x(200, 200, 2)) - lin(x(200, 200, 3)));
    hv = raw_develop(Hl{:});  hc = raw_develop(Hl{:}, 'highlights', 'clip');             % after white balance: 1.4 0.9 0.3, so (R-B)/(G-B) = 1.83
    check(sprintf('  a bright colour that did not clip keeps its hue (red-to-green balance %.2f for 1.83; plain clipping %.2f)', hue(hv), hue(hc)), ...
          abs(hue(hv) - 1.83) < 0.1 && hue(hc) < 1.3 && all(hv(50, 50, :) > 250));
    check('  unknown highlights mode is refused', ~isempty(strfind(err_of(@() raw_develop(Hl{:}, 'highlights', 'blend')), '''highlights'' must be')));
    % lens corrections (need the lensfun database)
    LN = 'Olympus M.Zuiko Digital ED 14-42mm f/3.5-5.6 II R';
    sh = struct('lens', {{'OLYMPUS M.14-42mm F3.5-5.6 II R'}}, 'focal', 14, 'aperture', 3.5, 'distance', 10, 'make', 'OM Digital Solutions', 'model', 'OM-5', 'crop', []);
    [~, Pl] = raw_lens([], sh);
    if ~Pl.applied && ~isempty(strfind(Pl.why, 'database was not found'))
      printf('  --    lens corrections: lensfun database not installed, skipped\n');
    else
      check('raw_lens: finds the profile from the name the camera writes', Pl.applied && strcmp(Pl.name, LN) && isequal(Pl.crop, [2 2]), [Pl.name ' ' Pl.why]);
      sh2 = sh;  sh2.lens = {'AF-S Nikkor 50mm f/1.4G'};  sh2.model = 'NIKON D610';  sh2.focal = 50;  [~, P2] = raw_lens([], sh2);
      check('  full-frame camera: the profile made on full frame, not the one from a smaller sensor', strcmp(P2.name, 'Nikon AF-S Nikkor 50mm f/1.4G') && isequal(P2.crop, [1 1]), P2.name);
      sh3 = sh;  sh3.focal = 16;  [~, P3] = raw_lens([], sh3);                         % calibrated at 14 and 18 mm
      check('  between calibrated focal lengths: half-way values', abs(P3.dist.b - (-0.074 - 0.048) / 2) < 1e-6 && abs(P3.dist.a - 0.0145) < 1e-6);
      sh4 = sh;  sh4.lens = {'Nonesuch 123mm f/9.9'};  [~, P4] = raw_lens([], sh4);
      check('  an unknown lens is reported, not guessed', ~P4.applied && ~isempty(strfind(P4.why, 'no profile')));
      % distortion: bend a picture as this lens does at 14 mm, then correct it
      hh = 300;  ww = 400;  [Xc, Yc] = meshgrid(single(1:ww) - (ww + 1) / 2, single(1:hh)' - (hh + 1) / 2);
      pat = @(x, y) 0.5 + 0.25 * sin(x / 6) .* cos(y / 9) + 0.2 * sin((x + 2 * y) / 14);
      c = Pl.dist;  fd = @(r) c.a * r .^ 3 + c.b * r .^ 2 + c.c * r + (1 - c.a - c.b - c.c);
      xu = Xc;  yu = Yc;  for it = 1:25, f = fd(hypot(xu, yu) / (hh / 2));  xu = Xc ./ f;  yu = Yc ./ f; end   % where each bent pixel comes from
      bent = pat(xu, yu);  P5 = Pl;  P5.vig = [];  P5.tca = [];
      [fix, P5] = raw_lens(repmat(single(bent), [1 1 3]), P5);  tru = pat(Xc, Yc);  in = false(hh, ww);  in(8:end-7, 8:end-7) = true;
      e0 = sqrt(mean((bent(in) - tru(in)) .^ 2));  e1 = sqrt(mean((fix(:, :, 2)(in) - tru(in)) .^ 2));
      check(sprintf('  distortion: a picture bent as the lens bends it comes back straight (error %.3f before, %.4f after)', e0, e1), e1 < e0 / 20 && P5.scale == 1);
      % vignetting: an evenly lit wall, darkened as the profile says
      v = Pl.vig;  r2 = (Xc .^ 2 + Yc .^ 2) / (hypot(hh, ww) / 2) ^ 2;  wall = single(0.5 * (1 + v.k1 * r2 + v.k2 * r2 .^ 2 + v.k3 * r2 .^ 3));
      P6 = Pl;  P6.dist = [];  P6.tca = [];  ev = raw_lens(repmat(wall, [1 1 3]), P6);
      check(sprintf('  vignetting: a wall darkened to %.0f%% in the corners comes back even', 200 * wall(1, 1)), wall(1, 1) < 0.25 && max(abs(ev(:) - 0.5)) < 1e-4);
      % colour fringes: red drawn larger than green by the profile's amount, on a mosaic
      t7 = Pl.tca;  P7 = Pl;  P7.dist = [];  P7.vig = [];  P7.tca.br = 40 * t7.br;  P7.tca.vr = 1 + 40 * (t7.vr - 1);  P7.tca.bb = 0;  P7.tca.vb = 1;   % 40 x, to be measurable on 400 pixels
      ku = sqrt((4 / 3) ^ 2 + 1) / (hypot(hh, ww) / 2);  gr = @(x, y) P7.tca.br * (ku * hypot(x, y)) .^ 2 + P7.tca.vr;
      xs = Xc;  ys = Yc;  for it = 1:25, g = gr(xs, ys);  xs = Xc ./ g;  ys = Yc ./ g; end
      mo = single(pat(Xc, Yc));  red = single(pat(xs, ys));  mo(1:2:end, 1:2:end) = red(1:2:end, 1:2:end);
      mf = raw_lens(mo, P7, '', '', 'RGGB');  tr = pat(Xc, Yc);  rs = false(hh, ww);  rs(9:2:end-8, 9:2:end-8) = true;
      e0 = sqrt(mean((mo(rs) - tr(rs)) .^ 2));  e1 = sqrt(mean((mf(rs) - tr(rs)) .^ 2));  rs(:) = true;  rs(1:2:end, 1:2:end) = false;
      check(sprintf('  colour fringes: red pixels of a mosaic move back into register (error %.3f before, %.4f after); green and blue untouched', e0, e1), e1 < e0 / 5 && isequal(mf(rs), mo(rs)));
      % through the pipeline
      [ol, Il] = raw_develop(A{:}, 'demosaic', 'half', 'lens', LN, 'focal', 14, 'aperture', 3.5);  nm = {Il.steps.name};
      check('raw_develop: a named lens is applied, and both lens steps say what they did', ~isequal(ol, d1) && Il.lens.applied && ...
            ~isempty(strfind(Il.steps(strcmp(nm, 'Colour fringes')).what, 'red moved')) && ~isempty(strfind(Il.steps(strcmp(nm, 'Lens')).what, 'distortion')));
      [o2, I2] = raw_develop(A{:}, 'demosaic', 'half', 'lens', LN, 'focal', 14, 'aperture', 3.5, 'fringes', false);  n2 = {I2.steps.name};
      [o3, I3] = raw_develop(A{:}, 'demosaic', 'half', 'lens', LN, 'focal', 14, 'aperture', 3.5, 'vignetting', false, 'distortion', false);
      [o4, I4] = raw_develop(A{:}, 'demosaic', 'half', 'lens', LN, 'focal', 14, 'aperture', 3.5, 'fringes', false, 'vignetting', false, 'distortion', false);
      [o5, I5] = raw_develop(A{:}, 'demosaic', 'half', 'lens', LN, 'focal', 14, 'aperture', 3.5, 'distortion', false);
      check('  each lens correction can be left out, and the steps say which', ~isequal(o2, ol) && ~isequal(o3, ol) && ~isequal(o2, o3) && isequal(o4, d1) && ...
            ~isempty(strfind(I2.steps(strcmp(n2, 'Colour fringes')).what, '''fringes'', false')) && isempty(I2.lens.tca) && ~isempty(I2.lens.dist) && ...
            ~isempty(strfind(I3.steps(strcmp(n2, 'Lens')).what, 'are off')) && ~isempty(strfind(I5.steps(strcmp(n2, 'Lens')).what, '(distortion: off)')) && ...
            isequal(size(o5), size(ol)) && ~isempty(strfind(err_of(@() raw_develop(A{:}, 'fringes', 'no')), 'must be true or false')));
      check('  a TIFF names no lens: nothing is corrected unless asked; a lens that cannot be found is an error', ~I1.lens.applied && ...
            ~isempty(strfind(I1.steps(strcmp({I1.steps.name}, 'Lens')).what, 'TIFF input')) && ...
            ~isempty(strfind(err_of(@() raw_develop(A{:}, 'lens', 'Nonesuch 123mm f/9.9', 'focal', 123, 'aperture', 9.9)), 'not possible')));
    end
    % noise: measured from the frame, then removed without blurring an edge
    randn('seed', 5);  na = 4e-4;  nb = 1e-6;  cl = 0.05 + 0.25 * (X > 400.5) + 0 * Y;   % a dark and a light half
    nz = cl + sqrt(na * cl + nb) .* randn(h, w);
    rp = 0.5 * (Y / h) .^ 2 + 0 * X;  [ea, eb] = raw_noise(single(rp + sqrt(na * rp + nb) .* randn(h, w)));   % black to mid-grey
    sg = @(a, b, x) sqrt(a * x + b);
    check(sprintf('raw_noise: finds the noise that was put in (at mid-grey %.4f for %.4f, at 2%% grey %.4f for %.4f)', sg(ea, eb, 0.18), sg(na, nb, 0.18), sg(ea, eb, 0.02), sg(na, nb, 0.02)), ...
          abs(sg(ea, eb, 0.18) / sg(na, nb, 0.18) - 1) < 0.1 && abs(sg(ea, eb, 0.02) / sg(na, nb, 0.02) - 1) < 0.1);
    imwrite(uint16(round(cl * 60000 + 2000)), 'cl.tif');  imwrite(uint16(round(nz * 60000 + 2000)), 'nz.tif');
    Nz = {'cfa', 'RGGB', 'bl', 2000, 'wl', 62000, 'M', eye(3), 'wb', [1 1 1], 'hot', 0, 'sharpen', [0 1], 'contrast', 0, 'expose', 'sensor', 'ev', 1.5};
    c0 = double(raw_develop('cl.tif', Nz{:}, 'nr', 0));  [n1, In] = raw_develop('nz.tif', Nz{:});  n1 = double(n1);  n0 = double(raw_develop('nz.tif', Nz{:}, 'nr', 0));
    gr = @(x) std((mean(x(50:550, [100:350, 450:700], :), 3) - mean(c0(50:550, [100:350, 450:700], :), 3))(:));
    check(sprintf('noise reduction: grain in flat areas down from %.1f to %.1f levels', gr(n0), gr(n1)), gr(n1) < gr(n0) / 2);
    ch = @(x) std((x(50:550, [100:350, 450:700], 1) - x(50:550, [100:350, 450:700], 2))(:));
    check(sprintf('  colour speckle down from %.1f to %.1f levels', ch(n0), ch(n1)), ch(n1) < ch(n0) / 3);
    pe = @(x) max(abs(mean(mean(x(50:550, 380:420, :), 3), 1) - mean(mean(c0(50:550, 380:420, :), 3), 1)));
    check(sprintf('  the edge between the halves stays where and as sharp as it was (profile off by %.1f of 132 levels at most)', pe(n1)), pe(n1) < 2);
    check('  info reports the measured noise', abs(In.noise(1) / na - 1) < 0.15);
    q0 = raw_develop(A{:}, 'nr', 0);  q1 = raw_develop(A{:});  dq = abs(double(q1) - double(q0));
    check(sprintf('  a frame without noise is left alone (changed by %.2f levels on average)', mean(dq(:))), mean(dq(:)) < 0.3 && max(dq(:)) <= 6, sprintf('max %d', max(dq(:))));
    check('  one strength for both, or [colour brightness]; nonsense is refused', isequal(raw_develop('nz.tif', Nz{:}, 'nr', 1), uint8(n1)) && ...
          ~isempty(strfind(err_of(@() raw_develop(A{:}, 'nr', [1 2 3])), '''nr'' must be')) && ~isempty(strfind(err_of(@() raw_develop(A{:}, 'nr', -1)), '''nr'' must be')));
    % orientation: turning the mosaic first must give the same picture as turning the result
    Rt = {A{:}, 'expose', 'sensor'};  r0 = raw_develop(Rt{:});  [~, I0] = raw_develop(Rt{:}, 'demosaic', 'half');
    for q = 1:3
      [rq, Iq] = raw_develop(Rt{:}, 'rotate', 90 * q);  dq = abs(double(rq) - double(rot90(r0, -q)));
      check(sprintf('rotate %d: the same picture as turning the finished one (differs by %.3f levels on average, %d at most)', 90 * q, mean(dq(:)), max(dq(:))), ...
            isequal(size(rq), size(rot90(r0, -q))) && mean(dq(:)) < 0.05 && max(dq(:)) <= 4 && Iq.rot == 90 * q);
    end
    [rq, Iq] = raw_develop(Rt{:}, 'rotate', 90, 'demosaic', 'half');
    check('  the colour pattern turns with the frame (RGGB becomes GRBG)', strcmp(I0.cfa, 'RGGB') && strcmp(Iq.cfa, 'GRBG'), Iq.cfa);
    [rn, In] = raw_develop(Rt{:}, 'rotate', 'none');
    check('  a TIFF records no orientation: not turned, and the step says so', I0.rot == 0 && isequal(rn, r0) && ~isempty(strfind(I0.steps(2).what, 'not turned')), I0.steps(2).what);
    [o, S] = evalc_quiet(@() raw_steps(A{:}, 'mode', 'none', 'rotate', 90));
    check('raw_steps on a turned frame: step 1 as recorded, the rest upright', isequal(size(S(1).img), [600 800]) && isequal(size(S(2).img), [800 600]) && ...
          isequal(size(o), [400 300 3]) && isequal(size(S(1).crop), size(S(2).crop)([2 1])));
    [o, S] = evalc_quiet(@() raw_steps(A{:}, 'mode', 'none', 'rotate', 90, 'roi', [101 201 100 150]));
    [o0, S0] = evalc_quiet(@() raw_steps(A{:}, 'mode', 'none', 'rotate', 90));
    check('  roi counts in the upright frame, and step 1 shows the same patch unturned', isequal(size(S(2).img), [100 150]) && isequal(size(S(1).img), [150 100]) && ...
          isequal(rot90(S(1).img, -1), S(2).img) && max(abs(double(S(end).img) - double(o0(51:100, 101:175, :)))(:)) <= 1);
    check('bad rotate value is refused', ~isempty(strfind(err_of(@() raw_develop(A{:}, 'rotate', 45)), '''rotate'' must be')));
    check('unknown demosaic mode is refused', ~isempty(strfind(err_of(@() raw_develop(A{:}, 'demosaic', 'ahd')), '''demosaic'' must be')));
    check('unknown option is refused', ~isempty(strfind(err_of(@() raw_steps(A{:}, 'foo', 1)), 'unknown option')));
    check('bad white balance is refused', ~isempty(strfind(err_of(@() raw_steps(A{:}, 'wb', 'auto')), '''wb'' must be')));
    check('bad hot-pixel ratios are refused', ~isempty(strfind(err_of(@() raw_steps(A{:}, 'hot', [3 5])), 'ratios')));
    check('roi outside the frame is refused', ~isempty(strfind(err_of(@() raw_steps(A{:}, 'mode', 'none', 'roi', [5000 5000 10 10])), 'outside')));
    check('missing file is reported', ~isempty(strfind(err_of(@() raw_steps('nope.NEF')), 'file not found')));
    check('a file that is not a raw file is reported', ~isempty(regexp(err_of(@() raw_read('id.cube')), 'cannot read|failed|not found', 'once')));
    check('no temp files left behind', numel(dir(fullfile(tempdir(), 'oct-*'))) <= 1);

    % ---------------------------------------------------------- real files
    sm = fullfile(here, '..', 'samples');
    K = {'AAA_2641.NEF', 'Nikon/D610',   [4028 6034], 0,   15311, [1.4766 1 1.9375],  [3 2], 0.92, 'Nikon AF-S Nikkor 50mm f/1.4G';
         'PB200163.ORF', 'Olympus/OM-5', [3912 5240], 256, 4095,  [1.4922 1 2.7188],  [9 1], 0.51, 'Olympus M.Zuiko Digital ED 14-42mm f/3.5-5.6 II R'};
    for k = 1:rows(K)
      f = fullfile(sm, K{k, 1});
      if ~exist(f, 'file'), printf('%s: not in ../samples, skipped\n', K{k, 1});  continue; end
      printf('%s\n', K{k, 1});
      [m, I] = raw_read(f);
      check('read: camera, size, pattern', strcmp(I.camera, K{k, 2}) && isequal(size(m), K{k, 3}) && strcmp(I.cfa, 'RGGB'), I.camera);
      check('read: black and white level', I.bl == K{k, 4} && I.wl == K{k, 5}, sprintf('%g %g', I.bl, I.wl));
      check('read: as-shot white balance', max(abs(I.mul - K{k, 6})) < 1e-3, mat2str(I.mul, 5));
      check('read: colour matrix rows sum to 1', ~isempty(I.M) && max(abs(sum(I.M, 2) - 1)) < 2e-3);
      check('read: orientation (held level: no turn)', isequal(I.rot, 0), mat2str(I.rot));
      x0 = single(m(1:2*floor(end/2), 1:2*floor(end/2)));  [ea, eb] = raw_noise(min((x0 - I.bl) / (I.wl - I.bl), 1));
      check(sprintf('sensor noise: %.2f%% of full scale at mid-grey', 100 * sqrt(0.18 * ea + eb)), abs(100 * sqrt(0.18 * ea + eb) / K{k, 8} - 1) < 0.05);
      if k == 1 && system('command -v dcraw >/dev/null 2>&1') == 0
        [md, Id] = raw_read(f, 'dcraw');  check('dcraw gives the identical mosaic', isequal(m, md));
      end
      x = single(m(1:2*floor(end/2), 1:2*floor(end/2)));  x = min((x - I.bl) / (I.wl - I.bl), 1);
      [a, n] = raw_dehot(x);  check(sprintf('hot pixels: %s replaced', mat2str(K{k, 7})), isequal(n, K{k, 7}), mat2str(n));
      lut = fullfile(sm, 'kodak_portra_400.cube');
      if exist(lut, 'file')
        [ol, Sl] = evalc_quiet(@() raw_steps(f, 'mode', 'none', 'lut', lut));  dl = raw_develop(f, 'lut', lut, 'demosaic', 'half');
        kl = find(strcmp({Sl.name}, 'Film LUT'));
        check('Kodak Portra 400 LUT: applied as its own step, same image from raw_develop', numel(Sl) == 17 && ~isempty(strfind(Sl(kl).what, '13^3')) && isequal(ol, dl));
      end
      [~, ~, ext] = fileparts(f);  ft = fullfile(tmp, ['turned' ext]);   % a copy tagged "camera held on its side"
      if system(sprintf('exiftool -q -n -Orientation=8 -o "%s" "%s" >/dev/null 2>&1', ft, f)) == 0 && exist(ft, 'file')
        [mt, It] = raw_read(ft);  [dt, Jt] = raw_develop(ft, 'demosaic', 'half');  [dn, Jn] = raw_develop(ft, 'demosaic', 'half', 'rotate', 'none');
        check('a copy tagged as shot on its side: read unturned, developed upright (270 degrees)', isequal(mt, m) && isequal(It.rot, 270) && Jt.rot == 270 && ...
              isequal(size(dt), [K{k, 3}([2 1]) / 2, 3]) && isequal(size(dn), [K{k, 3} / 2, 3]) && ...
              mean(abs(double(dt(:)) - double(rot90(dn, 1)(:)))) < 0.4);   % not 0: noise reduction works on blocks counted from the top left
        delete(ft);
      else
        printf('  --    orientation-tagged copy: exiftool not found, skipped\n');
      end
      if system('command -v exiftool >/dev/null 2>&1') == 0
        [~, Ij] = raw_develop(f, 'demosaic', 'half', 'save', 'meta.jpg');  [~, tx] = system('exiftool -s3 -Make -ISO -ColorSpace -Orientation meta.jpg');
        tx = strsplit(strtrim(tx), "\n");  [~, t0] = system(sprintf('exiftool -s3 -Make -ISO "%s"', f));  t0 = strsplit(strtrim(t0), "\n");
        check('saved JPEG carries the camera data and says sRGB', numel(tx) == 3 && isequal(tx(1:2), t0(1:2)) && strcmp(tx{3}, 'sRGB') && ~isempty(strfind(Ij.tagged, 'camera data')), strjoin(tx, ' | '));
      end
      [~, Pk] = raw_lens([], I.shot);
      if Pk.applied || isempty(strfind(Pk.why, 'database was not found'))
        check(sprintf('lens: %s', K{k, 9}), Pk.applied && strcmp(Pk.name, K{k, 9}) && ~isempty(Pk.dist) && ~isempty(Pk.tca), [Pk.name ' ' Pk.why]);
      end
      tic;  [o, S] = evalc_quiet(@() raw_steps(f, 'mode', 'none'));  t = toc;
      mc = squeeze(mean(mean(double(o), 1), 2))';
      check(sprintf('developed in %.0f s: half-size image, sensible exposure, no colour cast', t), ...
            isequal(size(o), [K{k, 3} / 2, 3]) && all(mc > 60 & mc < 220) && max(mc) / min(mc) < 1.6, mat2str(round(mc)));
    end
  unwind_protect_cleanup
    cd(od);  confirm_recursive_rmdir(false, 'local');  rmdir(tmp, 's');  warning(ws);  path(p0);
  end_unwind_protect
  ok = nfail == 0;
  if ok, printf('ALL PASSED\n'); else, printf('%d CHECK(S) FAILED\n', nfail); end
end

function varargout = evalc_quiet(f)                 % run f without its console output
  [~, varargout{1:nargout}] = evalc('[varargout{1:nargout}] = f();');
end
