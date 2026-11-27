function ok = raw_test()
% RAW_TEST  Regression test for raw_read, raw_dehot, raw_develop and raw_steps.
%
%   cd tests; raw_test          % prints one line per check, returns true if all pass
%
% Uses the real files in ../samples if they are there (AAA_2641.NEF from a
% Nikon D610, PB200163.ORF from an OM System OM-5); everything else is made up
% on the spot. Takes about a minute.

  here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..'));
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
    [a, n3] = raw_dehot_edges(mh, 3, 1.25);  check('raw_dehot_edges finds them too', mean(a(idx) ~= mh(idx)) > 0.97 && numel(n3) == 3);

    % -------------------------------------------------- pipeline, TIFF input
    printf('raw_steps on a made-up mosaic (TIFF input)\n');
    [X, Y] = meshgrid(single(1:w), single(1:h));
    R = 0.3 + 0.2 * sin(X / 50);  G = 0.4 + 0.2 * cos(Y / 40);  B = 0.2 + 0.1 * sin((X + Y) / 70);
    t = zeros(h, w, 'single');  t(1:2:end, 1:2:end) = R(1:2:end, 1:2:end);  t(1:2:end, 2:2:end) = G(1:2:end, 2:2:end);
    t(2:2:end, 1:2:end) = G(2:2:end, 1:2:end);  t(2:2:end, 2:2:end) = B(2:2:end, 2:2:end);  t(301, 401) = 1;
    imwrite(uint16(t * 16383), 'syn.tif');
    A = {'syn.tif', 'cfa', 'RGGB', 'bl', 0, 'wl', 16383, 'M', [1.6 -0.4 -0.2; -0.2 1.5 -0.3; 0 -0.5 1.5]};
    [o, S] = evalc_quiet(@() raw_steps(A{:}, 'mode', 'none'));
    check('half-size run: 14 steps, 300 x 400 output', numel(S) == 14 && isequal(size(o), [300 400 3]));
    check('  the planted hot pixel is reported', ~isempty(strfind(S(5).what, '(1 fixed')));
    check('  previews and detail crops are 8-bit images', all(arrayfun(@(s) isa(s.img, 'uint8') && isa(s.crop, 'uint8'), S)));
    [o, S] = evalc_quiet(@() raw_steps(A{:}, 'mode', 'none', 'demosaic', 'bilinear', 'ev', 1));
    check('bilinear run: 600 x 800 output', isequal(size(o), [600 800 3]));
    [o, S] = evalc_quiet(@() raw_steps(A{:}, 'mode', 'html', 'open', false));
    check('html mode writes the page and 28 images', exist('syn_steps/index.html', 'file') == 2 && numel(dir('syn_steps/*.png')) == 28);
    [o, S] = evalc_quiet(@() raw_steps(A{:}, 'mode', 'none', 'roi', [101 201 100 150]));
    check('roi: 1:1 crops, no detail crop', isequal(size(S(1).img), [100 150]) && isempty(S(1).crop));
    f = fopen('id.cube', 'w');  N = 9;  fprintf(f, 'LUT_3D_SIZE %d\n', N);
    for b = 0:N-1, for g = 0:N-1, for r = 0:N-1, fprintf(f, '%f %f %f\n', r / (N-1), g / (N-1), b / (N-1)); end, end, end
    fclose(f);
    [o1, S] = evalc_quiet(@() raw_steps(A{:}, 'mode', 'none', 'contrast', 0));
    [o2, S] = evalc_quiet(@() raw_steps(A{:}, 'mode', 'none', 'lut', 'id.cube'));
    check('identity film LUT changes nothing (1 level at most)', numel(S) == 15 && max(abs(double(o1(:)) - double(o2(:)))) <= 1);
    [o, S] = evalc_quiet(@() raw_steps(A{:}, 'mode', 'none', 'hotedges', true));
    check('hotedges option runs and reports three counts', ~isempty(strfind(S(5).what, 'beside edges')));
    % raw_develop: the same image without the previews
    [d1, I1] = raw_develop(A{:}, 'demosaic', 'half');  [o1h, S] = evalc_quiet(@() raw_steps(A{:}, 'mode', 'none'));
    check('raw_develop gives the same image as raw_steps for the same options', isequal(d1, o1h));
    d2 = raw_develop(A{:});  check('raw_develop defaults to full size', isequal(size(d2), [600 800 3]));
    check('  info records what was used', isequal(I1.size, [300 400]) && strcmp(I1.cfa, 'RGGB') && numel(I1.steps) == 14 && sum(I1.hot) == 1);
    d3 = raw_develop(A{:}, 'demosaic', 'half', 'lut', 'id.cube', 'save', 'o.png');
    check('  save writes the image it returns', isequal(imread('o.png'), d3));
    evalc('raw_develop(A{:}, ''demosaic'', ''half'');');
    check('  no output asked for: writes <name>.jpg', exist('syn.jpg', 'file') == 2);
    check('  bad save extension is refused before developing', ~isempty(strfind(err_of(@() raw_develop(A{:}, 'save', 'o.bmp')), 'must end in')));
    check('  display options belong to raw_steps', ~isempty(strfind(err_of(@() raw_develop(A{:}, 'mode', 'grid')), 'unknown option')));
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
    check('raw_steps with edge demosaic: full-size output, detail crop at full size', isequal(size(o), [600 800 3]) && isequal(size(S(end).crop), [256 384 3]) && ~isempty(strfind(S(8).what, 'Edge-directed')));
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
    K = {'AAA_2641.NEF', 'Nikon/D610',   [4028 6034], 0,   15311, [1.4766 1 1.9375],  [3 2];
         'PB200163.ORF', 'Olympus/OM-5', [3912 5240], 256, 4095,  [1.4922 1 2.7188],  [9 1]};
    for k = 1:rows(K)
      f = fullfile(sm, K{k, 1});
      if ~exist(f, 'file'), printf('%s: not in ../samples, skipped\n', K{k, 1});  continue; end
      printf('%s\n', K{k, 1});
      [m, I] = raw_read(f);
      check('read: camera, size, pattern', strcmp(I.camera, K{k, 2}) && isequal(size(m), K{k, 3}) && strcmp(I.cfa, 'RGGB'), I.camera);
      check('read: black and white level', I.bl == K{k, 4} && I.wl == K{k, 5}, sprintf('%g %g', I.bl, I.wl));
      check('read: as-shot white balance', max(abs(I.mul - K{k, 6})) < 1e-3, mat2str(I.mul, 5));
      check('read: colour matrix rows sum to 1', ~isempty(I.M) && max(abs(sum(I.M, 2) - 1)) < 2e-3);
      if k == 1 && system('command -v dcraw >/dev/null 2>&1') == 0
        [md, Id] = raw_read(f, 'dcraw');  check('dcraw gives the identical mosaic', isequal(m, md));
      end
      x = single(m(1:2*floor(end/2), 1:2*floor(end/2)));  x = min((x - I.bl) / (I.wl - I.bl), 1);
      [a, n] = raw_dehot(x);  check(sprintf('hot pixels: %s replaced', mat2str(K{k, 7})), isequal(n, K{k, 7}), mat2str(n));
      lut = fullfile(sm, 'kodak_portra_400.cube');
      if exist(lut, 'file')
        [ol, Sl] = evalc_quiet(@() raw_steps(f, 'mode', 'none', 'lut', lut));  dl = raw_develop(f, 'lut', lut, 'demosaic', 'half');
        kl = find(strcmp({Sl.name}, 'Film LUT'));
        check('Kodak Portra 400 LUT: applied as its own step, same image from raw_develop', numel(Sl) == 15 && ~isempty(strfind(Sl(kl).what, '13^3')) && isequal(ol, dl));
      end
      tic;  [o, S] = evalc_quiet(@() raw_steps(f, 'mode', 'none'));  t = toc;
      mc = squeeze(mean(mean(double(o), 1), 2))';
      check(sprintf('developed in %.0f s: half-size image, sensible exposure, no colour cast', t), ...
            isequal(size(o), [K{k, 3} / 2, 3]) && all(mc > 60 & mc < 200) && max(mc) / min(mc) < 1.6, mat2str(round(mc)));
    end
  unwind_protect_cleanup
    cd(od);  confirm_recursive_rmdir(false, 'local');  rmdir(tmp, 's');  warning(ws);
  end_unwind_protect
  ok = nfail == 0;
  if ok, printf('ALL PASSED\n'); else, printf('%d CHECK(S) FAILED\n', nfail); end
end

function varargout = evalc_quiet(f)                 % run f without its console output
  [~, varargout{1:nargout}] = evalc('[varargout{1:nargout}] = f();');
end
