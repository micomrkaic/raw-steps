function [out, info, S, pst] = raw_develop(fname, varargin)
% RAW_DEVELOP  Develop a Bayer raw file (NEF, ORF, ...) into an sRGB image.
%
%   img = raw_develop('AAA_2641.NEF');                          % full size, 8-bit sRGB
%   img = raw_develop('PB200163.ORF', 'lut', 'kodak_portra_400.cube');
%   raw_develop('AAA_2641.NEF', 'save', 'cat.jpg', 'ev', 0.5, 'lut', 'film.cube', 'lutmix', 0.7)
%   raw_develop('AAA_2641.NEF')                                 % no output asked for: writes AAA_2641.jpg
%   [img, info] = raw_develop('x.NEF', 'demosaic', 'half');     % half size, about twice as fast
%
% The same pipeline as raw_steps (which calls this function and adds a preview
% of every step): decode, orientation, black level, normalise, hot pixels, white balance,
% highlights, demosaic, noise reduction, colour matrix, exposure and tone,
% film LUT, sharpen, output. The same options give the same image, with one
% difference in the defaults: raw_develop demosaics at full size ('edge'),
% raw_steps at half size ('half') to keep its previews quick.
%
% Options (name, value; names are case-insensitive):
%   'save'      file to write: .jpg (quality 92), .png or .tif by its extension.
%               Without it, and when no output is asked for, <name>.jpg is
%               written in the current folder.
%   'demosaic'  'edge' (default: full size, edge-directed) | 'bilinear' (full
%               size, plain averaging: softer, coloured fringes on fine
%               detail) | 'half' (each 2x2 block becomes one pixel)
%   'wb'        'camera' (default: as shot, from the file) | 'grey' (grey world) | [gR gG gB]
%   'hot'       hot-pixel thresholds [ratio ratio2], or just ratio; 0 = off
%               (default [3 1.25]). See raw_dehot.m.
%   'hotedges'  true: use raw_dehot_edges.m, an experimental version with
%               extra tests for hot pixels right beside edges (default false)
%   'nr'        [chroma_sigma luma_sigma] in sensor pixels (default [3 0])
%   'expose'    'auto' (default: 99.5th percentile of the brightest channel
%               -> white) | 'sensor' (sensor saturation -> white, so 'ev'
%               is absolute, not relative to the scene)
%   'ev'        exposure compensation in stops (default 0). Highlights
%               above 0.8 roll off smoothly into white instead of clipping.
%   'contrast'  S-curve strength 0..0.9 (default 0.25)
%   'sharpen'   [amount sigma], sigma in sensor pixels (default [0.5 1])
%   'lut'       .cube 3-D LUT (G'MIC film LUTs, Resolve exports), applied after
%               exposure on sRGB-encoded values. Sets 'contrast' to 0 unless
%               you pass 'contrast' yourself (the LUT brings its own curve).
%   'lutmix'    LUT strength 0..1, blended in sRGB space (default 1)
%   'rotate'    'auto' (default: turn the picture upright as the camera recorded;
%               needs LibRaw's tools) | 'none' | 90, 180 or 270 degrees clockwise
%   'bl','wl','cfa','M'   override values read from the file ('cfa' as stored,
%               before the frame is turned)
%   'decoder'   'auto' (default: LibRaw's tools if installed, else dcraw) |
%               'libraw' | 'dcraw'. See raw_read.m.
%   'verbose'   true: print one line per step (default false)
%
% out  : 8-bit sRGB image, upright
% info : what was used: file, camera, decoder, cfa, bl, wl, wb (gains) and
%        wbsrc, M (colour matrix as applied), hot (pixels replaced per test),
%        rot (degrees turned clockwise), scale (exposure divisor), size, lut,
%        saved (file written, '' if none), and steps (name, what, time of each)
%
% For raw_steps only: 'preview', a function [img, crop, state] = f(state, x, sc,
% ismosaic, to8bit) called after every step; 'pstate', its initial state; and
% 'onrotate', state = f(state, quarter_turns), called once before the first
% preview. They fill the third and fourth outputs (steps with images, final state).

  o = opts(varargin{:});
  fname = tilde_expand(fname);                          % '~' is not expanded inside quotes
  if ~exist(fname, 'file')
    error('raw_develop: file not found: %s   (current folder: %s)', fname, pwd);
  end
  if ~isempty(o.lut)
    o.lut = tilde_expand(o.lut);
    if ~exist(o.lut, 'file'), error('raw_develop: LUT not found: %s', o.lut); end
  end
  S = struct('name', {}, 'what', {}, 'time', {}, 'img', {}, 'crop', {});
  pst = o.pstate;

  % ---------------------------------------------------------------- 1 decode
  t = tic;
  [m, info] = raw_read(fname, o.decoder);               % mosaic + what the file says about it
  if o.verbose
    fprintf('    %s%s\n', ifelse_str(isempty(info.camera), '', [info.camera ', ']), ['decoder: ' info.decoder]);
    fprintf('    %s\n', info.note{:});
  end
  if strcmp(info.decoder, 'tiff')
    miss = {};                                          % say every assumption made
    if isempty(o.cfa), miss{end+1} = 'CFA RGGB (''cfa''; valid only for TIFFs made with dcraw -t 0)'; end
    if isempty(o.bl),  miss{end+1} = 'black level 0 (''bl'')'; end
    if isempty(o.wl),  miss{end+1} = 'white level 16383 (''wl'')'; end
    if isempty(o.M),   miss{end+1} = 'no colour matrix, identity (''M'')'; end
    if ~isempty(miss)
      warning('raw_develop: TIFF input, assuming:\n   %s\nPass the option in brackets, or give the raw file instead.', ...
              strjoin(miss, '\n   '));
    end
  end
  for k = {'wl', 'cfa', 'M'}                            % user overrides
    if ~isempty(o.(k{1})), info.(k{1}) = o.(k{1}); end
  end
  if ~isempty(o.bl), info.bl = o.bl;  info.blc = o.bl * [1 1 1 1]; end
  m  = single(m(1:2*floor(end/2), 1:2*floor(end/2)));
  bl = info.bl;  wl = info.wl;  cfa = upper(info.cfa);
  if ~(isscalar(bl) && isscalar(wl) && wl > bl)
    error('raw_develop: need scalar black < white level, got bl %s, wl %s', mat2str(bl), mat2str(wl));
  end
  if numel(cfa) ~= 4 || nnz(cfa == 'R') ~= 1 || nnz(cfa == 'G') ~= 2 || nnz(cfa == 'B') ~= 1
    error('raw_develop: CFA must be a 2x2 Bayer pattern like RGGB, got ''%s''', cfa);
  end
  if ischar(o.rotate) && strcmpi(o.rotate, 'auto')      % how far to turn the frame, clockwise
    if isempty(info.rot), rot = 0;  rsrc = 'unknown';
    else, rot = info.rot;  rsrc = 'as recorded by the camera'; end
  elseif ischar(o.rotate), rot = 0;  rsrc = 'off';
  else, rot = o.rotate;  rsrc = 'as asked';
  end
  if ~isempty(o.onrotate), pst = o.onrotate(pst, rot / 90); end   % raw_steps wants to know before the first preview
  view_lin = [];                                        % previews of the linear steps: one fixed
  if ~isempty(o.preview)                                % gain for all of them, so they compare
    p = pct((m(1:7:end) - bl) / (wl - bl), 0.995);
    if ~(isfinite(p) && p > 0)
      warning('raw_develop: image is black after black level %g; preview gain set to 1', bl);
      p = 1;
    end
    gv = 1 / p;  view_lin = @(x) to8(x * gv);
  end
  [S, pst] = step(S, pst, o, 'Decode', sprintf(['Unpack the compressed %d x %d sensor values ' ...
          '(%s), colour pattern %s. Grey mosaic, raw numbers incl. black offset.'], ...
          size(m, 2), size(m, 1), info.decoder, cfa), t, @() m / (wl - bl), 1, true, view_lin);

  % ------------------------------------------------------------ orientation
  % Turned here, on the mosaic, so that every later step and preview is upright.
  % The colour pattern turns with the frame (both sides are even, so the 2x2
  % tiling stays a tiling). Most converters turn the finished image instead.
  t = tic;
  if rot ~= 0
    cfa0 = cfa;  q = rot / 90;
    m    = rot90(m, -q);                                % rot90 turns counter-clockwise
    P    = rot90(reshape(cfa, 2, 2)', -q);  cfa = reshape(P', 1, 4);
    if mod(q, 2), info.blc = info.blc([1 4 3 2]); end   % the green beside red is now the one below it
    [S, pst] = step(S, pst, o, 'Orientation', sprintf(['Turn the frame upright: %d degrees clockwise (%s). ' ...
            'The colour pattern turns with it: %s becomes %s.'], rot, rsrc, cfa0, cfa), t, ...
            @() m / (wl - bl), 1, true, view_lin);
  else
    switch rsrc
      case 'unknown', what = ['The file does not say which way up it is (dcraw and TIFF input do not ' ...
                              'report it): not turned. Pass ''rotate'', 90, 180 or 270 if it is sideways.'];
      case 'off',     what = 'Turning is off (''rotate'', ''none''): no change.';
      otherwise,      what = sprintf('The frame is upright already (%s): no change.', rsrc);
    end
    [S, pst] = step(S, pst, o, 'Orientation', what, t, [], 1, true, []);
  end
  [cR, cG, cB] = cfa_masks(cfa, size(m));               % which pixel is which colour

  % ------------------------------------------------------------- 2 linearise
  t = tic;
  [S, pst] = step(S, pst, o, 'Linearise', ['Undo the in-camera storage curve. Already done ' ...
          'by the decoder: no change.'], t, [], 1, false, []);

  % ----------------------------------------------------------- 3 black level
  t = tic;
  if any(abs(info.blc - bl) > 0.5)                      % a different offset per colour site
    rc = [1 1; 1 2; 2 1; 2 2];  rowR = rc(cfa == 'R', 1);
    for k = 1:4
      switch cfa(k)
        case 'R', b = info.blc(1);
        case 'B', b = info.blc(3);
        otherwise, b = info.blc(2 + 2 * (rc(k, 1) ~= rowR));   % green beside red, or beside blue
      end
      m(rc(k,1):2:end, rc(k,2):2:end) -= b;
    end
    how = sprintf('%g %g %g %g DN for R, G, B, G', info.blc);
  else
    m = m - bl;  how = sprintf('%g DN', bl);
  end
  [S, pst] = step(S, pst, o, 'Black level', sprintf(['Subtract the sensor offset (%s) ' ...
          'so that no light = 0.'], how), t, @() m / (wl - bl), 1, true, view_lin);

  % ------------------------------------------------------------- 4 normalise
  t = tic;
  m = min(m / (wl - bl), 1);
  [S, pst] = step(S, pst, o, 'Normalise', sprintf(['Divide by white - black (%g) so ' ...
          'saturation = 1; clip above.'], wl - bl), t, @() m, 1, true, view_lin);

  % ------------------------------------------------------------ 5 hot pixels
  t = tic;  nhot = 0;
  if o.hot(1) > 0 && o.hotedges
    [m, nhot] = raw_dehot_edges(m, o.hot(1), o.hot(2));          % experimental, see that file
  elseif o.hot(1) > 0
    [m, nhot] = raw_dehot(m, o.hot(1), o.hot(2));
  end
  if o.hot(1) > 0
    how = sprintf(' (%d fixed)', sum(nhot));
    if o.hot(2) > 0
      how = sprintf([', or %g x where that is far above the sensor noise (%d fixed: %d by the ' ...
                     'first test, %d by the second%s)'], o.hot(2), sum(nhot), nhot(1), nhot(2), ...
                     ifelse_str(numel(nhot) > 2, sprintf(', %d beside edges', nhot(min(3, end))), ''));
    end
    what = sprintf(['Replace isolated pixels brighter than %g x every same-colour ' ...
                    'neighbour%s. Real detail is kept: a lens spreads it over the 8 ' ...
                    'pixels around it too, and those must be undisturbed. Flat-field: ' ...
                    'not applied.'], o.hot(1), how);
  else
    what = 'Hot-pixel removal is off (''hot'', 0): no change. Flat-field: not applied.';
  end
  [S, pst] = step(S, pst, o, 'Hot pixels', what, t, @() m, 1, true, view_lin);

  % --------------------------------------------------------- 6 white balance
  t = tic;
  wbm = o.wb;                                           % opts() checked it
  if ischar(wbm) && strcmpi(wbm, 'camera') && isempty(info.mul)
    warning('raw_develop: no camera WB multipliers (%s); using grey world. Pass ''wb'' to choose.', ...
            ifelse_str(strcmp(info.decoder, 'tiff'), 'TIFF input', 'not found in the file'));
    wbm = 'grey';
  end
  if isnumeric(wbm)
    g = wbm(:)';  src = 'given';
  elseif strcmpi(wbm, 'camera')
    g = info.mul(1:3) / info.mul(2);  src = 'camera as-shot';
  else                                                  % grey world
    md = [median(m(cR)), median(m(cG)), median(m(cB))];   % all pixels: the answer must not depend on how the frame is turned
    g  = md(2) ./ md;  src = 'grey world';
    if ~all(isfinite(g) & g > 0)
      warning('raw_develop: grey world failed (channel medians %g %g %g); no white balance', md);
      g = [1 1 1];  src = 'none (grey world failed)';
    end
  end
  m(cR) *= g(1);  m(cG) *= g(2);  m(cB) *= g(3);
  g_wb = g;  src_wb = src;                              % (g and src are reused further down)
  [S, pst] = step(S, pst, o, 'White balance', sprintf(['Multiply R, G, B by %.3f %.3f %.3f ' ...
          '(%s) so that neutral objects come out neutral.'], g, src), t, ...
          @() m, 1, true, view_lin);

  % ------------------------------------------------------------ 7 highlights
  t = tic;
  hc = min(g);  nclip = nnz(m > hc);
  m  = min(m, hc);
  [S, pst] = step(S, pst, o, 'Highlights', sprintf(['Clip all channels at the lowest ' ...
          'saturation point (%.3f) so blown areas turn white, not pink ' ...
          '(%.2f%% of pixels).'], hc, 100 * nclip / numel(m)), t, ...
          @() m / hc, 1, true, view_lin);
  m = m / hc;

  % -------------------------------------------------------------- 8 demosaic
  t = tic;
  if strcmpi(o.demosaic, 'edge')
    rgb = demosaic_edge(m, cR, cG, cB);  sc = 1;
    how = ['Edge-directed: green is filled in along the direction in which the picture ' ...
           'changes least, with fine detail borrowed from the red or blue pixel underneath; ' ...
           'red and blue then follow green.'];
  elseif strcmpi(o.demosaic, 'bilinear')
    rgb = demosaic_bilinear(m, cR, cG, cB);  sc = 1;
    how = ['Bilinear: each missing colour is the average of its nearest neighbours of that ' ...
           'colour. Simple, soft, and prone to coloured fringes on fine detail.'];
  else
    rgb = superpixel(m, cfa);  sc = 2;
    how = sprintf('Each 2x2 %s block becomes one RGB pixel (half resolution).', cfa);
  end
  clear m;
  [S, pst] = step(S, pst, o, 'Demosaic', how, t, @() rgb, sc, false, view_lin);

  % ------------------------------------------------------- 9 noise reduction
  t = tic;
  Y  = (rgb(:,:,1) + 2 * rgb(:,:,2) + rgb(:,:,3)) / 4;
  C1 = rgb(:,:,1) - Y;  C2 = rgb(:,:,3) - Y;
  nr = [o.nr(:)' 0](1:2);                               % [chroma luma], sensor px
  if nr(1) > 0, C1 = gblur(C1, nr(1) / sc);  C2 = gblur(C2, nr(1) / sc); end
  if nr(2) > 0, Y = gblur(Y, nr(2) / sc); end
  R = Y + C1;  B = Y + C2;                              % invert the split
  rgb = cat(3, R, (4 * Y - R - B) / 2, B);
  clear Y C1 C2 R B;
  [S, pst] = step(S, pst, o, 'Noise reduction', sprintf(['Split into luma + chroma; blur ' ...
          'chroma (sigma %.1f sensor px) and luma (sigma %.1f sensor px).'], nr), ...
          t, @() rgb, sc, false, view_lin);

  % ---------------------------------------------------------- 10 colour matrix
  t = tic;
  if isempty(info.M), M = eye(3); else, M = double(info.M); end
  if ~isequal(size(M), [3 3]) || ~all(isfinite(M(:)))
    error('raw_develop: colour matrix must be a finite 3x3 matrix');
  end
  % Each row sum is the output for neutral input (1,1,1). After white balance,
  % neutral (including clipped highlights) must stay neutral, so rows must sum
  % to 1. Normalise, as dcraw does.
  rs = sum(M, 2)';
  if any(rs <= 0.1)
    error('raw_develop: colour matrix row sums %.3f %.3f %.3f: cannot normalise', rs);
  end
  if any(abs(rs - 1) > 1e-3)
    warning(['raw_develop: colour matrix row sums are %.3f %.3f %.3f, not 1 ' ...
             '(white would be tinted); normalising each row.'], rs);
    M = M ./ rs';
  end
  [h, w, ~] = size(rgb);
  rgb = reshape(reshape(rgb, [], 3) * single(M).', h, w, 3);
  [S, pst] = step(S, pst, o, 'Colour matrix', sprintf(['Camera RGB -> linear sRGB with a ' ...
          '3x3 matrix (diagonal %.2f %.2f %.2f; row sums %.2f %.2f %.2f -> 1 so ' ...
          'white stays white): restores saturation.'], diag(M), rs), ...
          t, @() rgb, sc, false, view_lin);

  % --------------------------------------------------------- 11 exposure+tone
  t = tic;
  mx = max(rgb, [], 3);                                 % brightest channel per pixel
  if strcmpi(o.expose, 'sensor')
    s = 1;  how = 'sensor saturation = white';
  else                                                  % meter on the brightest channel,
    s = pct(mx(1:31:end), 0.995);                       % not R, G, B pooled
    how = '99.5th percentile of the brightest channel = white';
  end
  s   = s / 2^o.ev;
  rgb = max(rgb / s, 0);  mx = max(mx / s, 0);
  % Highlight shoulder: below the knee k nothing changes; from k up to the
  % brightest value W the curve bends smoothly (slope 1 at k) to reach 1 at W,
  % so nothing is hard-clipped. Applied to the brightest channel and the same
  % factor used for R, G, B, so bright colours keep their hue; deeper into the
  % shoulder they fade toward white (as on film), reaching white only at W.
  k = 0.8;  W = max(mx(:));  nsh = 0;
  if W > 1
    a = (W - k) / (1 - k);
    i = mx > k;  u = (mx(i) - k) / (W - k);
    f = k + (1 - k) * a * u ./ (1 + (a - 1) * u);
    g = ones(size(mx), 'single');  g(i) = f ./ mx(i);
    d = zeros(size(mx), 'single');  d(i) = u .^ 2;     % desaturation 0..1
    rgb = rgb .* g;  mx = mx .* g;                     % brightest channel now = f
    rgb = rgb + (mx - rgb) .* d;                       % move toward grey of same level
    nsh = nnz(i);
    clear g d u f i;
  end
  clear mx;
  rgb = reshape(tone_lut(o.contrast)(q16(rgb)), h, w, 3);
  [S, pst] = step(S, pst, o, 'Exposure + tone', sprintf(['Scale so %s (%+g EV). Highlight ' ...
          'shoulder: values from %.2f up to the brightest (%.2f) roll off smoothly ' ...
          'to white instead of clipping, hue kept (%.2f%% of pixels). S-curve ' ...
          '(contrast %.2f) for punch.'], how, o.ev, k, max(W, 1), ...
          100 * nsh / (h * w), o.contrast), t, @() rgb, sc, false, @to8);

  % ------------------------------------------------------------ 11b film LUT
  if ~isempty(o.lut)
    t = tic;
    [C, N, lo, hi, mono] = cube_load(o.lut);
    e  = reshape(srgb_enc_lut()(q16(rgb)), [], 3);     % linear -> sRGB, 0..1; pixels x RGB
    if isequal(lo, [0 0 0]) && isequal(hi, [1 1 1])    % domain -> grid index 1..N
      x = 1 + e * (N - 1);                              % e is already 0..1
    else
      x = 1 + min(max((e - lo) ./ (hi - lo), 0), 1) * (N - 1);
    end
    y  = lut3(C, N, x, mono);
    if mono, y = repmat(y, 1, 3); end
    clear x;
    if o.lutmix ~= 1
      y = o.lutmix * y + (1 - o.lutmix) * e;            % blend in sRGB space
    end
    rgb = reshape(srgb_dec_lut()(q16(y)), h, w, 3);    % back to linear
    clear e y;
    [~, ln, le] = fileparts(o.lut);
    [S, pst] = step(S, pst, o, 'Film LUT', sprintf(['3-D LUT %s%s (%d^3%s), strength %.2f, ' ...
            'applied to sRGB-encoded values; S-curve contrast %.2f.'], ln, le, N, ...
            ifelse_str(mono, ', B&W', ''), o.lutmix, o.contrast), t, ...
            @() rgb, sc, false, @to8);
  end

  % --------------------------------------------------------- 12 lens geometry
  t = tic;
  [S, pst] = step(S, pst, o, 'Lens geometry', ['Distortion / lateral CA correction needs a ' ...
          'lens profile (lensfun): skipped, no change.'], t, [], 1, false, []);

  % ------------------------------------------------------------- 13 sharpen
  t = tic;
  if o.sharpen(1) > 0
    % Work on sRGB-encoded values (halos look even on dark and light sides) and
    % ADD the same luma correction to R, G and B: no ratio, so no blow-up in
    % near-black shadows, and colours are not scaled out of range.
    e  = reshape(srgb_enc_lut()(q16(rgb)), h, w, 3);
    Y  = 0.2126 * e(:,:,1) + 0.7152 * e(:,:,2) + 0.0722 * e(:,:,3);
    D  = o.sharpen(1) * (Y - gblur(Y, o.sharpen(2) / sc));
    rgb = reshape(srgb_dec_lut()(q16(e + D)), h, w, 3);   % q16 clips to 0..1
    clear e Y D;
  end
  [S, pst] = step(S, pst, o, 'Sharpen', sprintf(['Unsharp mask on sRGB-encoded luma (amount %.2f, ' ...
          'sigma %.1f sensor px), same correction added to R, G, B, to restore edge ' ...
          'contrast.'], o.sharpen(1), o.sharpen(2)), t, @() rgb, sc, false, @to8);

  % -------------------------------------------------------------- 14 encode
  t = tic;
  out = to8(rgb);
  [S, pst] = step(S, pst, o, 'Output encode', sprintf(['sRGB transfer curve and quantise ' ...
          'to 8 bits: %d x %d image ready for screen or JPEG.'], w, h), t, ...
          @() rgb, sc, false, @to8);         % preview from linear: average, then encode

  % ------------------------------------------------------------------ result
  saved = '';
  if isempty(o.save) && nargout == 0                    % nothing asked for: write a JPEG
    [~, base] = fileparts(fname);  o.save = [base '.jpg'];
  end
  if ~isempty(o.save)
    saved = tilde_expand(o.save);  [~, ~, ext] = fileparts(saved);
    switch lower(ext)
      case {'.jpg', '.jpeg'}, imwrite(out, saved, 'Quality', 92);
      otherwise, imwrite(out, saved);               % .png, .tif (opts checked the extension)
    end
    if o.verbose || nargout == 0, fprintf('   written %s  (%d x %d)\n', saved, w, h); end
  end
  info = struct('file', fname, 'camera', info.camera, 'decoder', info.decoder, 'cfa', cfa, ...
                'bl', bl, 'wl', wl, 'wb', g_wb, 'wbsrc', src_wb, 'M', M, 'hot', nhot, 'scale', s, ...
                'rot', rot, 'size', [h w], 'lut', o.lut, 'saved', saved, ...
                'steps', {rmfield(S, {'img', 'crop'})});
  if nargout == 0, clear out; end
end

% ======================================================================
function [S, pst] = step(S, pst, o, name, what, t, x, sc, ismosaic, fn)
% Record a finished step. x: function giving the data to preview ([]: the step
% changed nothing). The preview is made only when the caller asked for previews.
  el = toc(t);                                          % stop the clock before any preview is made
  k = numel(S) + 1;
  S(k).name = name;  S(k).what = what;  S(k).time = el;  S(k).img = [];  S(k).crop = [];
  if ~isempty(o.preview)
    if isempty(x), S(k).img = S(k-1).img;  S(k).crop = S(k-1).crop;
    else, [S(k).img, S(k).crop, pst] = o.preview(pst, x(), sc, ismosaic, fn); end
  end
  if o.verbose, fprintf('%2d  %-16s %6.2f s   %s\n', k, name, el, what); end
end

function o = opts(varargin)
  o = struct('demosaic', 'edge', 'wb', 'camera', 'hot', [3 1.25], 'hotedges', false, ...
             'nr', [3 0], 'ev', 0, 'expose', 'auto', 'contrast', 0.25, 'sharpen', [0.5 1], ...
             'lut', '', 'lutmix', 1, 'bl', [], 'wl', [], 'cfa', [], 'M', [], 'decoder', 'auto', ...
             'rotate', 'auto', 'save', '', 'verbose', false, 'preview', [], 'pstate', [], 'onrotate', []);
  if mod(numel(varargin), 2)
    error('raw_develop: options must be name, value pairs');
  end
  fn = fieldnames(o);
  given = {};
  for i = 1:2:numel(varargin)
    j = find(strcmpi(fn, varargin{i}), 1);            % case-insensitive ('M' or 'm')
    if isempty(j), error('raw_develop: unknown option ''%s''', varargin{i}); end
    o.(fn{j}) = varargin{i + 1};  given{end + 1} = fn{j};
  end
  if ~isempty(o.lut) && ~any(strcmp(given, 'contrast')), o.contrast = 0; end
  if ~isnumeric(o.hot) || ~any(numel(o.hot) == [1 2]) || ~all(isfinite(o.hot) & o.hot >= 0)
    error('raw_develop: ''hot'' must be a ratio or [ratio ratio2], 0 = off');
  end
  if isscalar(o.hot), o.hot = [o.hot 1.25]; end     % second test on by default
  o.hot = double(o.hot(:)');
  if o.hot(1) > 0 && (o.hot(1) <= 1 || (o.hot(2) > 0 && (o.hot(2) <= 1 || o.hot(2) > o.hot(1))))
    error('raw_develop: ''hot'' ratios must be above 1, and ratio2 no larger than ratio');
  end
  if ~(ischar(o.demosaic) && any(strcmpi(o.demosaic, {'edge', 'bilinear', 'half'})))
    error('raw_develop: ''demosaic'' must be ''edge'', ''bilinear'' or ''half''');
  end
  if ~((ischar(o.rotate) && any(strcmpi(o.rotate, {'auto', 'none'}))) || ...
       (isnumeric(o.rotate) && isscalar(o.rotate) && any(o.rotate == [0 90 180 270])))
    error('raw_develop: ''rotate'' must be ''auto'', ''none'', 0, 90, 180 or 270');
  end
  if ~ischar(o.save), error('raw_develop: ''save'' must be a file name'); end
  if ~isempty(o.save)                               % say so before developing, not after
    [~, ~, ext] = fileparts(o.save);
    if ~any(strcmpi(ext, {'.jpg', '.jpeg', '.png', '.tif', '.tiff'}))
      error('raw_develop: ''save'' must end in .jpg, .png or .tif, got ''%s''', o.save);
    end
  end
  if isnumeric(o.wb)
    if numel(o.wb) ~= 3 || ~all(isfinite(o.wb) & o.wb > 0)
      error('raw_develop: ''wb'' must be ''camera'', ''grey'' or three positive gains [gR gG gB]');
    end
  elseif ~(ischar(o.wb) && any(strcmpi(o.wb, {'camera', 'grey', 'gray'})))
    error('raw_develop: ''wb'' must be ''camera'', ''grey'' or three positive gains [gR gG gB]');
  end
end

function [cR, cG, cB] = cfa_masks(cfa, sz)
  rc = [1 1; 1 2; 2 1; 2 2];
  cR = false(sz);  cG = cR;  cB = cR;
  for k = 1:4
    r = rc(k, 1):2:sz(1);  c = rc(k, 2):2:sz(2);
    switch cfa(k)
      case 'R', cR(r, c) = true;
      case 'G', cG(r, c) = true;
      case 'B', cB(r, c) = true;
    end
  end
end

function rgb = superpixel(m, cfa)
  rc = [1 1; 1 2; 2 1; 2 2];
  pl = @(k) m(rc(k,1):2:end, rc(k,2):2:end);
  iG = find(cfa == 'G');
  rgb = cat(3, pl(find(cfa == 'R')), (pl(iG(1)) + pl(iG(2))) / 2, pl(find(cfa == 'B')));
end

function rgb = demosaic_bilinear(m, cR, cG, cB)
  kRB = single([1 2 1; 2 4 2; 1 2 1] / 4);
  kG  = single([0 1 0; 1 4 1; 0 1 0] / 4);
  % Pad by 1 pixel with the row/column 2 in from each edge: same CFA colour as
  % the missing one, so border pixels average the neighbours they have instead
  % of being darkened by zero padding.
  ri = [2, 1:rows(m), rows(m) - 1];  ci = [2, 1:columns(m), columns(m) - 1];
  m  = m(ri, ci);
  rgb = cat(3, conv2(m .* cR(ri, ci), kRB, 'valid'), conv2(m .* cG(ri, ci), kG, 'valid'), ...
               conv2(m .* cB(ri, ci), kRB, 'valid'));
end

function rgb = demosaic_edge(m, cR, cG, cB)
% Edge-directed demosaic (Hamilton and Adams' method, with soft direction
% weights and a clamp).
% Green, at every red or blue pixel:
%   - two estimates, one from the left and right green neighbours, one from
%     those above and below. Each is their average plus a correction from the
%     pixel's own colour: if red (or blue) here is higher than 2 pixels away on
%     both sides, green is very likely higher here too. That correction is
%     what restores fine detail; plain averaging throws it away.
%   - each estimate is kept between its two real green neighbours, so noise
%     and edges where the colours move in opposite directions cannot push it
%     outside what was measured;
%   - the two are mixed by how much the picture changes in each direction
%     (measured over 3 x 3 pixels, to be steady in noise): along an edge the
%     change is small and that estimate takes over, so edges are not blurred
%     across.
% Red and blue: the differences red - green and blue - green change slowly
% across a picture, so they are interpolated by plain averaging and green is
% added back.
  [h, w] = size(m);
  ri = [3 2, 1:h, h-1 h-2];  ci = [3 2, 1:w, w-1 w-2];    % pad by 2 with same-colour sites
  m = m(ri, ci);  R = cR(ri, ci);  G = cG(ri, ci);  B = cB(ri, ci);
  i = 3:h+2;  j = 3:w+2;                             % the real frame inside the padding
  c  = m(i, j);
  l1 = m(i, j-1);  r1 = m(i, j+1);  u1 = m(i-1, j);  d1 = m(i+1, j);
  lapH = 2 * c - m(i, j-2) - m(i, j+2);  lapV = 2 * c - m(i-2, j) - m(i+2, j);
  gH = min(max((l1 + r1) / 2 + lapH / 4, min(l1, r1)), max(l1, r1));
  gV = min(max((u1 + d1) / 2 + lapV / 4, min(u1, d1)), max(u1, d1));
  k3 = ones(3, 1, 'single');
  wH = 1 ./ (conv2(k3, k3', abs(l1 - r1) + abs(lapH), 'same') .^ 2 + 1e-6);
  wV = 1 ./ (conv2(k3, k3', abs(u1 - d1) + abs(lapV), 'same') .^ 2 + 1e-6);
  clear l1 r1 u1 d1 lapH lapV;
  g = (wH .* gH + wV .* gV) ./ (wH + wV);
  clear gH gV wH wV;
  Gi = G(i, j);  g(Gi) = c(Gi);                      % measured green stays as measured
  % red and blue from their differences to green
  gp = g(ri, ci);                                    % green, padded like m
  kRB = single([1 2 1; 2 4 2; 1 2 1] / 4);
  dr = conv2((m - gp) .* R, kRB, 'same');  db = conv2((m - gp) .* B, kRB, 'same');
  r = g + dr(i, j);  b = g + db(i, j);
  Ri = R(i, j);  r(Ri) = c(Ri);  Bi = B(i, j);  b(Bi) = c(Bi);
  rgb = cat(3, r, g, b);
end

function y = gblur(x, sigma)                        % separable, edge-normalised
  persistent key nrm
  if sigma <= 0, y = x; return; end                 % 'sharpen', [a 0] etc.
  r = ceil(3 * sigma);  k = single(exp(-(-r:r).^2 / (2 * sigma^2)));  k = k / sum(k);
  kk = [size(x) sigma];
  if ~isequal(kk, key)
    % edge weights are separable too: outer product of two 1-D sums
    nrm = conv(ones(rows(x), 1, 'single'), k(:), 'same') * ...
          conv(ones(1, columns(x), 'single'), k, 'same');  key = kk;
  end
  y = conv2(k, k, x, 'same') ./ nrm;
end

function v = pct(x, p)
  x = sort(x(:));  v = double(x(max(1, ceil(p * numel(x)))));
end

function q = q16(x)                                 % linear 0..1 -> index 1..65535
  q = uint16(x * 65534) + 1;    % uint16() rounds and saturates; +1 saturates at 65535
                                % (same result as round(min(max(x,0),1)*65534)+1, NaN -> 1)
end

function y = to8(x)                                 % linear -> 8-bit sRGB
  persistent L
  if isempty(L), L = uint8(round(255 * srgb_enc((0:65534)' / 65534))); end
  y = L(q16(x));
end

function L = tone_lut(a)                            % S-curve in sRGB space, linear in/out
  e = srgb_enc((0:65534)' / 65534);
  e = e - a * sin(2 * pi * e) / (2 * pi);
  L = single(srgb_dec(e));
end

function [C, N, lo, hi, mono] = cube_load(fname)   % parse a .cube 3-D LUT
  txt = fileread(fname);
  t = regexp(txt, 'LUT_3D_SIZE\s+(\d+)', 'tokens', 'once');
  if isempty(t), error('raw_steps: %s is not a 3-D .cube LUT', fname); end
  N  = str2double(t{1});
  lo = cube_domain(txt, 'DOMAIN_MIN', [0 0 0]);
  hi = cube_domain(txt, 'DOMAIN_MAX', [1 1 1]);
  d  = sscanf(regexprep(txt, '^\s*[A-Za-z#][^\n]*', '', 'lineanchors'), '%f');
  if numel(d) ~= 3 * N^3
    error('raw_steps: %s: expected %d values, got %d', fname, 3 * N^3, numel(d));
  end
  C    = reshape(single(d), 3, N, N, N);              % red varies fastest
  mono = isequal(C(1,:), C(2,:), C(3,:));
end

function y = lut3(C, N, x, mono)                   % trilinear 3-D LUT lookup
% x: pixels x 3 grid coordinates (1..N). The 8 corner indices and weights are
% computed once for all output channels (interp3 redid them per channel).
% Works in chunks of 16k pixels: small enough to stay in CPU cache (measured
% 2x faster than 1M-pixel chunks) and keeps memory bounded.
  T = reshape(C, 3, []).';                          % N^3 x 3, row = r + N(g-1) + N^2(b-1)
  if mono, T = T(:, 1); end
  np = rows(x);  y = zeros(np, columns(T), 'single');  cs = 2^14;
  for s = 1:cs:np
    j  = s:min(s + cs - 1, np);
    i0 = min(floor(x(j,:)), N - 1);  f = x(j,:) - i0;
    b0 = double(i0(:,1) + N * (i0(:,2) - 1) + N^2 * (i0(:,3) - 1));
    acc = zeros(numel(j), columns(T), 'single');
    for db = 0:1
      wb = db * f(:,3) + (1 - db) * (1 - f(:,3));
      for dg = 0:1
        wg = wb .* (dg * f(:,2) + (1 - dg) * (1 - f(:,2)));
        for dr = 0:1
          wt  = wg .* (dr * f(:,1) + (1 - dr) * (1 - f(:,1)));
          acc = acc + wt .* T(b0 + dr + N * dg + N^2 * db, :);
        end
      end
    end
    y(j,:) = acc;
  end
end

function v = cube_domain(txt, key, default)
  t = regexp(txt, [key '([^\n]*)'], 'tokens', 'once');
  if isempty(t), v = default; else, v = sscanf(t{1}, '%f')'; end
end

function s = ifelse_str(c, a, b)
  if c, s = a; else, s = b; end
end

function L = srgb_enc_lut()                         % index 1..65535 -> sRGB 0..1
  persistent T
  if isempty(T), T = single(srgb_enc((0:65534)' / 65534)); end
  L = T;
end

function L = srgb_dec_lut()                         % index 1..65535 -> linear 0..1
  persistent T
  if isempty(T), T = single(srgb_dec((0:65534)' / 65534)); end
  L = T;
end

function y = srgb_enc(x)
  y = 12.92 * x;  i = x > 0.0031308;  y(i) = 1.055 * x(i) .^ (1/2.4) - 0.055;
end

function x = srgb_dec(y)
  x = y / 12.92;  i = y > 0.04045;  x(i) = ((y(i) + 0.055) / 1.055) .^ 2.4;
end
