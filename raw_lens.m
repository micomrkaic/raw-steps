function [rgb, P] = raw_lens(rgb, shot, lens, db, cfa)
% RAW_LENS  Correct colour fringes, vignetting and distortion of a lens,
% with calibration data from the lensfun database.
%
%   [~, P]   = raw_lens([], shot)                   % look the lens up
%   [m, P]   = raw_lens(m, P, '', '', 'RGGB')       % mosaic: colour fringes
%   [rgb, P] = raw_lens(rgb, P)                     % RGB image: vignetting and distortion
%   [~, P]   = raw_lens([], shot, 'Nikon AF-S Nikkor 50mm f/1.4G')   % name the profile yourself
%   [~, P]   = raw_lens([], shot, 'auto', '/path/to/lensfun/version_1')
%
% Two places in the pipeline, because the corrections belong in different
% ones. Colour fringes are corrected on the Bayer mosaic, before demosaicing:
% a demosaic builds the fine detail of red and blue from green, and shifting
% whole colour planes afterwards would move that borrowed detail to the wrong
% place. Vignetting and distortion are corrected on the RGB image.
%
% rgb  : Bayer mosaic (2-D, with cfa given) or linear RGB image (3-D), single,
%        the full frame, not a crop; [] to only look the lens up
% cfa  : colour pattern of the mosaic's top-left 2x2 pixels, e.g. 'RGGB'
% shot : a profile P from an earlier call, or what is known about the
%        picture, as raw_read reports it:
%          lens      cell array of names the file gives for the lens
%          focal     focal length in mm
%          aperture  f-number
%          distance  focus distance in m ([] if unknown)
%          make, model   of the camera (for its sensor size)
%          crop      crop factor if known ([] otherwise)
% lens : 'auto' (default: match shot.lens against the database) or a lens name
% db   : folder with lensfun's .xml files; '' looks in the usual places
% P    : what was found and done: applied (true/false), why (reason if not),
%        name (profile used), crop (camera, calibration), did (one line per
%        correction), scale (enlargement needed to leave no empty border),
%        and the coefficients for this shot: tca (colour fringes), vig
%        (vignetting), dist (distortion). To leave one correction out, empty
%        its field before the next call:  P.tca = [];
%
% Three corrections, each only if the profile has data for it:
%   colour fringes   red and blue drawn slightly larger or smaller than green
%                    (lateral chromatic aberration): every red and blue pixel
%                    of the mosaic is taken from radius r (b r^2 + c r + v)
%                    in its own colour plane.
%   vignetting       corners darker than the centre. Each pixel is divided by
%                    1 + k1 r^2 + k2 r^4 + k3 r^6, r = distance from the centre
%                    (1 at the corner of the calibration camera's sensor).
%   distortion       straight lines bent (barrel, pincushion). The corrected
%                    picture takes each pixel from where the lens actually put
%                    it: radius r becomes r (a r^3 + b r^2 + c r + 1 - a - b - c)
%                    (lensfun's "ptlens" model; "poly3" and "poly5" likewise).
% Each resampling is bilinear.
%
% Where this differs from lensfun itself: values between calibrated focal
% lengths are interpolated linearly (lensfun fits a curve through four), and
% the picture is enlarged just enough to leave no empty border, never reduced.
% The lens is assumed centred on the picture.
%
% Checked on real frames: distortion against the corrected preview an OM
% System OM-5 stores in its raw files, colour fringes by measuring how far red
% and blue sit from green before and after (see the README). Not checked
% against lensfun's own output.

  if nargin < 3 || isempty(lens), lens = 'auto'; end
  if nargin < 4, db = ''; end
  if nargin < 5, cfa = ''; end
  if isfield(shot, 'applied')                       % a profile from an earlier call
    P = shot;
    if ~P.applied || isempty(rgb), return; end
    if ndims(rgb) == 2, [rgb, P] = fringes(rgb, P, cfa); else, [rgb, P] = shading_geometry(rgb, P); end
    return;
  end
  P = struct('applied', false, 'why', '', 'name', '', 'crop', [], 'aspect', 1.5, 'scale', 1, 'did', {{}}, ...
             'dist', [], 'tca', [], 'vig', []);
  [D, where] = database(db);
  if isempty(D)
    P.why = ['the lensfun database was not found (install it: apt install liblensfun-data-v1, ' ...
             'or brew install lensfun; or pass its folder as ''lensdb'')'];
    return;
  end
  if ~(isfield(shot, 'focal') && ~isempty(shot.focal) && shot.focal > 0)
    P.why = 'the file does not give the focal length';  return;
  end
  % ---- the camera: its mount and sensor size
  cam = find_camera(D, shot);
  crop = [];  if isfield(shot, 'crop'), crop = shot.crop; end
  if ~isempty(cam), crop = cam.crop; end
  % ---- the lens
  names = {};
  if ~strcmpi(lens, 'auto'), names = {lens};
  elseif isfield(shot, 'lens'), names = shot.lens(~cellfun(@isempty, shot.lens)); end
  if isempty(names)
    P.why = 'the file does not name the lens (exiftool reads more lens names; or pass ''lens'')';  return;
  end
  [L, note] = find_lens(D, names, cam, crop, ~strcmpi(lens, 'auto'));
  if isempty(L), P.why = note;  return; end
  if isempty(crop), crop = L.crop; end              % nothing known: as the calibration camera
  P.name = L.name;  P.crop = [crop L.crop];  P.aspect = L.aspect;
  % ---- this shot's coefficients
  f = shot.focal;
  P.dist = at_focal(L.dist, f);  P.tca = at_focal(L.tca, f);
  ap = [];  if isfield(shot, 'aperture'), ap = shot.aperture; end
  ds = [];  if isfield(shot, 'distance'), ds = shot.distance; end
  P.vig = at_shot(L.vig, f, ap, ds, L.frange);
  if isempty(P.dist) && isempty(P.tca) && isempty(P.vig)
    P.why = sprintf('the profile "%s" has no data for %g mm', L.name, f);  return;
  end
  P.applied = true;
  if isempty(rgb), return; end
  if ndims(rgb) == 2, [rgb, P] = fringes(rgb, P, cfa); else, [rgb, P] = shading_geometry(rgb, P); end
end

% ======================================================================
function [hd, kv, ku, x, y] = units(P, h, w)        % this image in the units of the calibration
  hd = sqrt(h ^ 2 + w ^ 2) / 2;                     % half diagonal, pixels
  kv = (P.crop(2) / P.crop(1)) / hd;                % pixels -> vignetting radius (1 = calibration corner)
  ku = kv * sqrt(P.aspect ^ 2 + 1);                 % pixels -> distortion radius (1 = half its short side)
  x = single((1:w) - (w + 1) / 2);  y = single((1:h)' - (h + 1) / 2);
end

function [m, P] = fringes(m, P, cfa)                % colour fringes, on the mosaic
  if isempty(P.tca), return; end
  if numel(cfa) ~= 4, error('raw_lens: a mosaic needs its colour pattern (5th argument, e.g. ''RGGB'')'); end
  [h, w] = size(m);  [hd, ~, ku, x, y] = units(P, h, w);  c = P.tca;  mv = [0 0];
  rc = [1 1; 1 2; 2 1; 2 2];  b = [c.br c.bb];  cc = [c.cr c.cb];  v = [c.vr c.vb];
  for q = 1:2
    k = find(upper(cfa) == 'RB'(q));  i0 = rc(k, 1);  j0 = rc(k, 2);
    p = m(i0:2:end, j0:2:end);  [ph, pw] = size(p);
    xs = x(j0:2:end);  ys = y(i0:2:end);            % where this colour's pixels sit, from the centre
    gm1 = @(r) (b(q) * r + cc(q)) .* r + (v(q) - 1);     % this colour was drawn 1 + gm1 times as large as green
    g  = field(@(xx, yy) gm1(ku * sqrt(xx .^ 2 + yy .^ 2)), xs, ys, 8);
    mv(q) = max(abs(gm1(ku * hypot(x([1 1 end]), y([1 round(end / 2) 1])')(:)))) * hd;
    px = min(max((1:pw) + xs .* g / 2, 1), pw);     % where to take each pixel from, in its own plane
    py = min(max((1:ph)' + ys .* g / 2, 1), ph);    % (never from beyond the edge)
    clear g;
    x0 = min(floor(px), pw - 1);  fx = px - x0;  clear px;
    y0 = min(floor(py), ph - 1);  fy = py - y0;  clear py;
    i  = int32(y0) + (int32(x0) - 1) * int32(ph);  clear x0 y0;
    p  = p(:);                                      % (taking from a column is quicker than from a matrix)
    m(i0:2:end, j0:2:end) = (1 - fy) .* ((1 - fx) .* p(i) + fx .* p(i + ph)) + fy .* ((1 - fx) .* p(i + 1) + fx .* p(i + ph + 1));
  end
  P.did{end + 1} = sprintf('colour fringes: red moved by up to %.1f, blue by up to %.1f pixels', mv);
end

function [rgb, P] = shading_geometry(rgb, P)        % vignetting and distortion, on the RGB image
  [h, w, ~] = size(rgb);  [hd, kv, ku, x, y] = units(P, h, w);

  if ~isempty(P.vig)
    v = P.vig;  gain = @(r2) 1 ./ max(1 + r2 .* (v.k1 + r2 .* (v.k2 + r2 * v.k3)), 0.125);
    rgb = rgb .* field(@(xx, yy) gain(kv ^ 2 * (xx .^ 2 + yy .^ 2)), x, y, 8);
    P.did{end + 1} = sprintf('vignetting: corners brightened %.2f x', gain(kv ^ 2 * (x(1) ^ 2 + y(1) ^ 2)));
  end
  if isempty(P.dist), return; end

  c = P.dist;                                       % dfun: source radius / corrected radius
  switch c.model
    case 'ptlens', dfun = @(r) ((c.a * r + c.b) .* r + c.c) .* r + (1 - c.a - c.b - c.c);
    case 'poly3',  dfun = @(r) 1 - c.k1 + c.k1 * (r .* r);
    case 'poly5',  dfun = @(r) 1 + (r .* r) .* (c.k1 + c.k2 * (r .* r));
    otherwise,     P.dist = [];  return;            % a model this code does not know
  end
  % enlarge until no border pixel is taken from outside the frame
  t  = linspace(-1, 1, 65);  e = ones(size(t));
  bx = [t, t, -e, e] * (w - 1) / 2;  by = [-e, e, t, t] * (h - 1) / 2;
  inside = @(s) all(abs(bx / s .* dfun(ku * hypot(bx, by) / s)) <= w / 2 & ...       % up to the outer rim
                    abs(by / s .* dfun(ku * hypot(bx, by) / s)) <= h / 2);         % of the outermost pixels
  s = 1;
  if ~inside(1)
    lo = 1;  hi = 2;
    for it = 1:30, s = (lo + hi) / 2;  if inside(s), hi = s; else, lo = s; end, end
    s = hi;
  end
  P.scale = s;
  x = x / s;  y = y / s;
  fd = field(@(xx, yy) dfun(ku * sqrt(xx .^ 2 + yy .^ 2)), x, y, 8);
  P.did{end + 1} = sprintf('distortion: corners moved by %+.1f%% of their distance from the centre%s', ...
                           100 * (dfun(ku * hypot(x(1), y(1))) - 1), ifelse_str(s > 1.0005, sprintf(', picture enlarged %.1f%%', 100 * (s - 1)), ''));
  px = min(max(x .* fd + (w + 1) / 2, 1), w);       % where the lens put each pixel
  py = min(max(y .* fd + (h + 1) / 2, 1), h);       % (never beyond the edge)
  clear fd;
  x0 = min(floor(px), w - 1);  fx = px - x0;  clear px;
  y0 = min(floor(py), h - 1);  fy = py - y0;  clear py;
  i  = int32(y0) + (int32(x0) - 1) * int32(h);  clear x0 y0;
  i = i(:);  fx = fx(:);  fy = fy(:);
  w11 = fx .* fy;  w01 = fx - w11;  w10 = fy - w11;  w00 = 1 - fx - w10;  clear fx fy;   % the four weights
  rgb = reshape(rgb, [], 3);                        % pixels x colours: all three taken in one go
  rgb = reshape(w00 .* rgb(i, :) + w10 .* rgb(i + 1, :) + w01 .* rgb(i + int32(h), :) + w11 .* rgb(i + int32(h + 1), :), h, w, 3);
end

function z = field(fun, x, y, c)
% A smooth function of position at every pixel, cheaply: worked out at the
% centre of every c x c block (and one block beyond each edge), then filled in
% between by straight lines. x: row of column positions, y: column of row
% positions, both evenly spaced. For lens corrections the result is within
% 0.004% (a gain) and 0.004 pixel (a shift) of working it out at every pixel.
  w = numel(x);  h = numel(y);  dx = x(min(2, w)) - x(1);  dy = y(min(2, h)) - y(1);
  c = min(c, 2 ^ floor(log2(max(min(h, w) / 400, 1))));   % a small picture needs a finer grid: at least 400 blocks across
  if c < 2, z = single(fun(x, y));  return; end
  xc = x(1) - dx / 2 + ((0:ceil(w / c) + 1) - 0.5) * c * dx;
  yc = y(1) - dy / 2 + ((0:ceil(h / c) + 1)' - 0.5) * c * dy;
  g  = single([1, 2 * ones(1, c - 1), 1] / (2 * c));
  z  = conv2(g, g, kron(single(fun(xc, yc)), ones(c, 'single')), 'same');
  z  = z(c + (1:h), c + (1:w));
end

function c = at_focal(T, f)                         % calibration at focal length f: linear between neighbours
  c = [];
  if isempty(T), return; end
  fl = [T.focal];  [fl, ix] = sort(fl);  T = T(ix);
  if f <= fl(1), c = T(1);  return; end
  if f >= fl(end), c = T(end);  return; end
  k = find(fl <= f, 1, 'last');  u = (f - fl(k)) / (fl(k + 1) - fl(k));
  c = T(k);
  if ~strcmp(T(k).model, T(k + 1).model), if u > 0.5, c = T(k + 1); end, return; end
  for n = fieldnames(c)'
    if isnumeric(c.(n{1})), c.(n{1}) = (1 - u) * T(k).(n{1}) + u * T(k + 1).(n{1}); end
  end
end

function c = at_shot(T, f, ap, ds, frange)          % vignetting at this focal length, aperture and distance:
  c = [];                                           % nearby calibrations, weighted by closeness (as lensfun does)
  if isempty(T) || isempty(ap) || ~(ap > 0), return; end
  if isempty(ds) || ~(ds > 0), ds = 1000; end       % unknown: far away
  df = max(frange(2) - frange(1), 0);  if df == 0, df = 1; end
  d = sqrt((([T.focal] - f) / df) .^ 2 + (4 ./ [T.aperture] - 4 / ap) .^ 2 + (0.1 ./ [T.distance] - 0.1 / ds) .^ 2);
  [dm, k] = min(d);
  if dm > 1, return; end                            % nothing calibrated anywhere near
  if dm < 1e-4, c = T(k);  return; end
  wgt = 1 ./ d .^ 3.5;  wgt = wgt / sum(wgt);
  c = T(k);  c.k1 = sum(wgt .* [T.k1]);  c.k2 = sum(wgt .* [T.k2]);  c.k3 = sum(wgt .* [T.k3]);
end

% ---------------------------------------------------------------- database
function [D, where] = database(db)
  persistent cache
  D = [];  where = '';
  dirs = {db};
  if isempty(db)
    home = getenv('HOME');
    dirs = {fullfile(home, '.local', 'share', 'lensfun', 'updates', 'version_1'), ...
            fullfile(home, '.local', 'share', 'lensfun'), ...
            '/usr/share/lensfun/version_1', '/usr/share/lensfun', '/usr/local/share/lensfun/version_1', ...
            '/usr/local/share/lensfun', '/opt/homebrew/share/lensfun/version_1', '/opt/homebrew/share/lensfun'};
  end
  for k = 1:numel(dirs)
    if ~isempty(dirs{k}) && ~isempty(glob(fullfile(dirs{k}, '*.xml'))), where = dirs{k};  break; end
  end
  if isempty(where), return; end
  if ~isempty(cache) && strcmp(cache.where, where), D = cache;  return; end
  D = struct('where', where, 'lens', {{}}, 'cam', struct('make', {}, 'model', {}, 'mount', {}, 'crop', {}), ...
             'mount', struct('name', {}, 'compat', {}));
  files = glob(fullfile(where, '*.xml'));
  for k = 1:numel(files)
    txt = fileread(files{k});
    D.lens = [D.lens, regexp(txt, '<lens>.*?</lens>', 'match')];     % kept as text, read when needed
    cm = regexp(txt, '<camera>.*?</camera>', 'match');
    for q = 1:numel(cm)
      c = struct('make', {tags(cm{q}, 'maker')}, 'model', {tags(cm{q}, 'model')}, 'mount', '', 'crop', []);
      t = tags(cm{q}, 'mount');  if ~isempty(t), c.mount = t{1}; end
      t = tags(cm{q}, 'cropfactor');  if ~isempty(t), c.crop = str2double(t{1}); end
      D.cam(end + 1) = c;
    end
    mt = regexp(txt, '<mount>\s*<name>.*?</mount>', 'match');
    for q = 1:numel(mt)
      t = tags(mt{q}, 'name');
      D.mount(end + 1) = struct('name', t{1}, 'compat', {tags(mt{q}, 'compat')});
    end
  end
  cache = D;
end

function t = tags(txt, name)                        % contents of every <name ...>...</name>
  t = regexp(txt, ['<' name '(?:\s[^>]*)?>([^<]*)</' name '>'], 'tokens');
  t = cellfun(@(c) strtrim(strrep(c{1}, '&amp;', '&')), t, 'UniformOutput', false);
end

function cam = find_camera(D, shot)
  cam = [];
  m = '';  if isfield(shot, 'model'), m = lower(strtrim(shot.model)); end
  if isempty(m), return; end
  for k = 1:numel(D.cam)
    for q = 1:numel(D.cam(k).model)
      dm = lower(D.cam(k).model{q});
      if strcmp(dm, m) || (numel(dm) > numel(m) && strcmp(dm(end - numel(m):end), [' ' m]))
        cam = D.cam(k);
        if ~isempty(cam.crop), return; end
      end
    end
  end
end

function [L, note] = find_lens(D, names, cam, crop, forced)
  L = [];  note = '';
  ok = {};                                          % mounts this camera takes
  if ~isempty(cam) && ~isempty(cam.mount)
    ok = {cam.mount};
    k = find(strcmp({D.mount.name}, cam.mount), 1);
    if ~isempty(k), ok = [ok, D.mount(k).compat]; end
  end
  best = -Inf;  bk = 0;  bn = '';  second = -Inf;
  for q = 1:numel(names)
    S = features(names{q});
    if isempty(S.focal), continue; end
    key = sprintf('%gmm', S.focal(1));              % cheap first sieve: the focal length as printed
    if numel(S.focal) > 1, key = sprintf('%g-%gmm', S.focal); end
    for k = 1:numel(D.lens)
      if isempty(strfind(strrep(D.lens{k}, ' ', ''), key)), continue; end
      md = tags(D.lens{k}, 'model');
      if isempty(md), continue; end
      Pn = features(md{1});
      if ~isequal(size(Pn.focal), size(S.focal)) || any(abs(Pn.focal - S.focal) > 0.6), continue; end
      if ~isempty(Pn.ap) && ~isempty(S.ap) && abs(Pn.ap(1) - S.ap(1)) > 0.15, continue; end
      if ~forced
        if ~isempty(ok) && ~any(ismember(tags(D.lens{k}, 'mount'), ok)), continue; end
        t = tags(D.lens{k}, 'cropfactor');          % calibrated on a smaller sensor: does not reach our corners
        if ~isempty(crop) && ~isempty(t) && str2double(t{1}) > crop * 1.02, continue; end
      end
      sc = 2 * numel(intersect(S.words, Pn.words)) - numel(setdiff(Pn.words, S.words)) - 0.5 * numel(setdiff(S.words, Pn.words));
      if sc > best, second = best;  best = sc;  bk = k;  bn = md{1};
      elseif sc > second && ~strcmp(md{1}, bn), second = sc; end
    end
  end
  if bk == 0 || best <= 0
    note = sprintf('no profile in the lensfun database matches "%s" (pass ''lens'' with a name from the database to choose one)', strjoin(names, '" / "'));
    return;
  end
  L = read_lens(D.lens{bk});
end

function F = features(name)                         % focal length(s), widest aperture(s) and the other words of a lens name
  s = lower(name);  s = strrep(s, 'f/', 'f');  s = regexprep(s, '1:(\d)', 'f$1');
  F = struct('focal', [], 'ap', [], 'words', {{}});
  [t, m] = regexp(s, '(\d+(?:\.\d+)?)(?:\s*-\s*(\d+(?:\.\d+)?))?\s*mm', 'tokens', 'match', 'once');
  if ~isempty(t), F.focal = str2double(t(~cellfun(@isempty, t)));  s = strrep(s, m, ' '); end
  [t, m] = regexp(s, 'f(\d+(?:\.\d+)?)(?:\s*-\s*(\d+(?:\.\d+)?))?', 'tokens', 'match', 'once');
  if ~isempty(t), F.ap = str2double(t(~cellfun(@isempty, t)));  s = strrep(s, m, ' '); end
  w = regexp(s, '[a-z0-9]+(?:-[a-z0-9]+)*', 'match');
  F.words = unique(w);
end

function L = read_lens(txt)
  md = tags(txt, 'model');
  L = struct('name', md{1}, 'crop', 1, 'aspect', 1.5, 'frange', [0 0], 'dist', [], 'tca', [], 'vig', []);
  t = tags(txt, 'cropfactor');  if ~isempty(t), L.crop = str2double(t{1}); end
  t = tags(txt, 'aspect-ratio');
  if ~isempty(t)
    v = str2double(strsplit(t{1}, ':'));
    if numel(v) == 2, L.aspect = v(1) / v(2); elseif numel(v) == 1 && v > 0, L.aspect = v; end
    if L.aspect < 1, L.aspect = 1 / L.aspect; end
  end
  Fn = features(md{1});  if ~isempty(Fn.focal), L.frange = [Fn.focal(1) Fn.focal(end)]; end
  L.dist = entries(txt, 'distortion', struct('model', '', 'focal', 0, 'a', 0, 'b', 0, 'c', 0, 'k1', 0, 'k2', 0));
  L.tca  = entries(txt, 'tca', struct('model', '', 'focal', 0, 'vr', 1, 'vb', 1, 'cr', 0, 'cb', 0, 'br', 0, 'bb', 0, 'kr', 1, 'kb', 1));
  L.vig  = entries(txt, 'vignetting', struct('model', '', 'focal', 0, 'aperture', 0, 'distance', 0, 'k1', 0, 'k2', 0, 'k3', 0));
  for k = 1:numel(L.tca)                            % the "linear" model is poly3 with only v
    if strcmp(L.tca(k).model, 'linear'), L.tca(k).vr = L.tca(k).kr;  L.tca(k).vb = L.tca(k).kb;  L.tca(k).model = 'poly3'; end
  end
  if ~isempty(L.tca), L.tca = L.tca(strcmp({L.tca.model}, 'poly3')); end
  if ~isempty(L.vig), L.vig = L.vig(strcmp({L.vig.model}, 'pa')); end
  if ~isempty(L.dist), fl = [L.dist.focal];  L.frange = [min([L.frange(1), fl]), max([L.frange(2), fl])];  if L.frange(1) == 0, L.frange(1) = min(fl); end, end
end

function T = entries(txt, name, proto)              % every <name attr="value" ... /> as a struct like proto
  T = repmat(proto, 0, 1);
  e = regexp(txt, ['<' name '\s([^>]*?)/?>'], 'tokens');
  for k = 1:numel(e)
    a = regexp(e{k}{1}, '([\w-]+)\s*=\s*"([^"]*)"', 'tokens');
    c = proto;
    for q = 1:numel(a)
      n = a{q}{1};
      if ~isfield(c, n), continue; end
      if ischar(proto.(n)), c.(n) = a{q}{2}; else, c.(n) = str2double(a{q}{2}); end
    end
    T(end + 1) = c;
  end
end

function s = ifelse_str(c, a, b)
  if c, s = a; else, s = b; end
end
