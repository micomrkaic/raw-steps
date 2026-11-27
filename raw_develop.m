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
% highlights, colour fringes, demosaic, noise reduction, lens, colour matrix, exposure and tone,
% film LUT, sharpen, output. The same options give the same image, with one
% difference in the defaults: raw_develop demosaics at full size ('edge'),
% raw_steps at half size ('half') to keep its previews quick.
%
% Options (name, value; names are case-insensitive):
%   'save'      file to write: .jpg (quality 92), .png or .tif by its extension.
%               Without it, and when no output is asked for, <name>.jpg is
%               written in the current folder (<name>.tif for 16 bits).
%               The file is marked as sRGB. If exiftool is installed, the
%               camera, lens, date and exposure are copied from the raw file.
%   'bits'      8 (default) or 16 bits per colour, for .tif and .png. 16 keeps
%               smooth gradients through heavy editing later; a JPEG holds 8.
%   'demosaic'  'edge' (default: full size, edge-directed) | 'bilinear' (full
%               size, plain averaging: softer, coloured fringes on fine
%               detail) | 'half' (each 2x2 block becomes one pixel)
%   'wb'        'camera' (default: as shot, from the file) | 'grey' (grey world) | [gR gG gB]
%   'hot'       hot-pixel thresholds [ratio ratio2], or just ratio; 0 = off
%               (default [3 1.25]). See raw_dehot.m.
%   'hotedges'  true: use experimental/raw_dehot_edges.m, a version with
%               extra tests for hot pixels right beside edges (default false)
%   'highlights' 'recover' (default: a clipped pixel is raised to what the
%               colours beside it that did not clip suggest, and bright colours
%               that never clipped are kept; see raw_highlights.m) | 'clip'
%               (cut every colour where the first one clips: blown areas are
%               flat white, as most simple converters make them)
%   'nr'        noise reduction strength [colour brightness], or one number for
%               both (default [1 1]); 0 = off. The sensor noise is measured in
%               the frame itself; 1 smooths what that noise explains and keeps
%               what stands above it, so the same setting suits ISO 100 and
%               ISO 6400. Try [1 0.5] to keep some grain.
%   'lens'      'auto' (default: correct vignetting, distortion and colour fringes
%               if the file names its lens and the lensfun database has it;
%               otherwise the step says why not and changes nothing) | 'off' |
%               a lens name from the database, to choose the profile yourself.
%               See raw_lens.m. Naming lenses mostly needs exiftool.
%   'fringes', 'vignetting', 'distortion'   false leaves that one lens
%               correction out (default true for all three). A profile
%               describes a typical copy of a lens; if yours differs, a
%               correction can do more harm than good.
%   'lensdb'    folder with lensfun's .xml files, if not in a usual place
%   'focal', 'aperture'   focal length in mm and f-number, if the file does not
%               record them (a manual lens) or records them wrongly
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
%   'lutinterp' how colours between the LUT's grid points are filled in:
%               'trilinear' (default) | 'tetrahedral' (what DaVinci Resolve and
%               OpenColorIO offer; pick it to match a LUT made there)
%   'rotate'    'auto' (default: turn the picture upright as the camera recorded;
%               needs LibRaw's tools) | 'none' | 90, 180 or 270 degrees clockwise
%   'bl','wl','cfa','M'   override values read from the file ('cfa' as stored,
%               before the frame is turned)
%   'decoder'   'auto' (default: LibRaw's tools if installed, else dcraw) |
%               'libraw' | 'dcraw'. See raw_read.m.
%   'verbose'   true: print one line per step (default false)
%
% out  : sRGB image, upright; uint8, or uint16 with 'bits', 16
% info : what was used: file, camera, decoder, cfa, bl, wl, wb (gains) and
%        wbsrc, M (colour matrix as applied), hot (pixels replaced per test),
%        rot (degrees turned clockwise), noise ([a b]: sensor noise variance =
%        a * level + b, see raw_noise.m), scale (exposure divisor), size, lut,
%        saved (file written, '' if none), tagged (how it was marked), lens
%        (profile used and what was corrected, see raw_lens.m), and
%        steps (name, what, time of each)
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
  if ~isempty(o.focal),    info.shot.focal = o.focal; end
  if ~isempty(o.aperture), info.shot.aperture = o.aperture; end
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
  rc = [1 1; 1 2; 2 1; 2 2];                            % the four sites of the pattern, as cfa lists them
  site = @(x, k) x(rc(k,1):2:end, rc(k,2):2:end);       % all pixels of site k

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
  t = tic;  nhot = 0;  noise = [];
  if o.hot(1) > 0 && o.hotedges
    if exist('raw_dehot_edges', 'file') ~= 2            % lives in experimental/, off the usual path
      addpath(fullfile(fileparts(mfilename('fullpath')), 'experimental'));
    end
    if exist('raw_dehot_edges', 'file') ~= 2
      error('raw_develop: ''hotedges'' needs experimental/raw_dehot_edges.m beside raw_develop.m');
    end
    [m, nhot] = raw_dehot_edges(m, o.hot(1), o.hot(2));
  elseif o.hot(1) > 0
    [m, nhot, noise] = raw_dehot(m, o.hot(1), o.hot(2));   % it measures the sensor noise on the way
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
  if isempty(noise), [na, nb] = raw_noise(m); else, na = noise(1);  nb = noise(2); end   % variance = na * level + nb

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
    kg = find(cfa == 'G');                              % all pixels: the answer must not depend on how the frame is turned
    md = [median(site(m, find(cfa == 'R'))(:)), median([site(m, kg(1))(:); site(m, kg(2))(:)]), ...
          median(site(m, find(cfa == 'B'))(:))];
    g  = md(2) ./ md;  src = 'grey world';
    if ~all(isfinite(g) & g > 0)
      warning('raw_develop: grey world failed (channel medians %g %g %g); no white balance', md);
      g = [1 1 1];  src = 'none (grey world failed)';
    end
  end
  sat = m >= 0.98;                                      % clipped on the sensor (for the next step)
  gs = arrayfun(@(c) g('RGB' == c), cfa);               % gain of each of the four sites
  m  = m .* repmat(single(reshape(gs, 2, 2)'), size(m) / 2);
  g_wb = g;  src_wb = src;                              % (g and src are reused further down)
  [S, pst] = step(S, pst, o, 'White balance', sprintf(['Multiply R, G, B by %.3f %.3f %.3f ' ...
          '(%s) so that neutral objects come out neutral.'], g, src), t, ...
          @() m, 1, true, view_lin);

  % ------------------------------------------------------------ 7 highlights
  t = tic;
  hc = min(g);                                          % where the first colour clips, after white balance
  if strcmpi(o.highlights, 'clip')
    nclip = nnz(m > hc);  m = min(m, hc);
    what = sprintf(['Clip all channels at the lowest saturation point (%.3f) so blown areas turn ' ...
                    'white, not pink (%.2f%% of pixels).'], hc, 100 * nclip / numel(m));
  else
    [m, nh] = raw_highlights(m, sat, cfa);
    what = sprintf(['%.2f%% of the sensor pixels are clipped. A clipped pixel only says "at least ' ...
                    'this much": where the other colours at that spot did not clip, it is raised to ' ...
                    'what they suggest (%.2f%% of pixels); where all clipped, the spot becomes white ' ...
                    '(%.2f%%). Unclipped pixels are not touched.'], 100 * nnz(sat) / numel(m), ...
                    100 * nh / numel(m));
  end
  clear sat;
  [S, pst] = step(S, pst, o, 'Highlights', what, t, @() m / hc, 1, true, view_lin);
  m = m / hc;                                           % 1 = the level at which the first colour clips

  % ------------------------------------------------------- 7b colour fringes
  % The lens draws red and blue a little larger or smaller than green. Put
  % right here, on the mosaic: the demosaic that follows builds the fine detail
  % of red and blue from green, which only works if they are in register.
  t = tic;
  lensP = struct('applied', false, 'why', 'turned off', 'name', '', 'did', {{}}, 'tca', [], 'vig', [], 'dist', []);
  if ~strcmpi(o.lens, 'off')
    if strcmp(info.decoder, 'tiff') && strcmpi(o.lens, 'auto')
      lensP.why = 'TIFF input says nothing about the lens';
    else
      [~, lensP] = raw_lens([], info.shot, o.lens, o.lensdb);
      if ~lensP.applied && ~strcmpi(o.lens, 'auto')
        error('raw_develop: lens corrections asked for but not possible: %s', lensP.why);
      end
    end
  end
  if ~o.fringes,    lensP.tca  = []; end                % each of the three can be left out
  if ~o.vignetting, lensP.vig  = []; end
  if ~o.distortion, lensP.dist = []; end
  if lensP.applied && ~isempty(lensP.tca)
    [m, lensP] = raw_lens(m, lensP, '', '', cfa);
    [S, pst] = step(S, pst, o, 'Colour fringes', sprintf(['The lens draws red and blue slightly larger or smaller ' ...
            'than green, which shows as coloured edges towards the corners. Lensfun profile "%s" at %g mm: %s, ' ...
            'each in its own colour plane.'], lensP.name, info.shot.focal, lensP.did{end}), t, @() m, 1, true, view_lin);
  else
    if strcmpi(o.lens, 'off'), what = 'Lens corrections are off (''lens'', ''off''): no change.';
    elseif ~lensP.applied,     what = sprintf('Colour fringes not corrected: %s.', lensP.why);
    elseif ~o.fringes,         what = 'The correction of colour fringes is off (''fringes'', false): no change.';
    else,                      what = sprintf('The profile "%s" has no data on colour fringes: no change.', lensP.name); end
    [S, pst] = step(S, pst, o, 'Colour fringes', what, t, [], 1, true, []);
  end

  % -------------------------------------------------------------- 8 demosaic
  t = tic;
  rgb = demosaic(m, cfa, o.demosaic);  sc = 1 + strcmpi(o.demosaic, 'half');
  if strcmpi(o.demosaic, 'edge')
    how = ['Edge-directed: green is filled in along the direction in which the picture ' ...
           'changes least, with fine detail borrowed from the red or blue pixel underneath; ' ...
           'red and blue then follow green.'];
  elseif strcmpi(o.demosaic, 'bilinear')
    how = ['Bilinear: each missing colour is the average of its nearest neighbours of that ' ...
           'colour. Simple, soft, and prone to coloured fringes on fine detail.'];
  else
    how = sprintf('Each 2x2 %s block becomes one RGB pixel (half resolution).', cfa);
  end
  clear m;
  [S, pst] = step(S, pst, o, 'Demosaic', how, t, @() rgb, sc, false, view_lin);

  % ------------------------------------------------------- 9 noise reduction
  t = tic;
  how = sprintf(['sensor noise measured in this frame: %.2f%% of full scale in the dark, ' ...
                 '%.2f%% at mid-grey'], 100 * sqrt(nb), 100 * sqrt(na * 0.18 + nb));
  if all(o.nr == 0)
    what = sprintf('Noise reduction is off (''nr'', 0): no change (%s).', how);
  elseif min(size(rgb, 1), size(rgb, 2)) < 64
    what = 'Image too small for noise reduction: no change.';
  else
    rgb = denoise(rgb, o.nr, na, nb, g_wb / hc, sc, cfa, o.demosaic);
    what = sprintf(['Split into brightness and colour and smooth each, but only by as much as ' ...
                    'noise explains (%s; strength: colour %g, brightness %g). Edges and detail ' ...
                    'that stand above the noise are kept.'], how, o.nr);
  end
  [S, pst] = step(S, pst, o, 'Noise reduction', what, t, @() rgb, sc, false, view_lin);

  % -------------------------------------------------------------- 9b lens
  % Here, in linear light and before exposure is set: darkened corners are a
  % property of the light that reached the sensor. After noise reduction, so
  % that the noise is still as the sensor made it when it is measured against.
  t = tic;
  if lensP.applied && (~isempty(lensP.vig) || ~isempty(lensP.dist))
    nd = numel(lensP.did);  [rgb, lensP] = raw_lens(rgb, lensP);
    off = '';
    if ~o.vignetting, off = ' (vignetting: off)'; elseif ~o.distortion, off = ' (distortion: off)'; end
    [S, pst] = step(S, pst, o, 'Lens', sprintf(['Correct what the lens did, with the lensfun profile "%s" ' ...
            'at %g mm, f/%g: %s%s.%s'], lensP.name, info.shot.focal, info.shot.aperture, ...
            strjoin(lensP.did(nd + 1:end), '; '), off, ...
            ifelse_str(isempty(lensP.dist), '', ' Resampled once (bilinear).')), t, @() rgb, sc, false, view_lin);
  else
    if strcmpi(o.lens, 'off'), what = 'Lens corrections are off (''lens'', ''off''): no change.';
    elseif ~lensP.applied,     what = sprintf('Vignetting and distortion not corrected: %s.', lensP.why);
    elseif ~o.vignetting && ~o.distortion
      what = 'Vignetting and distortion corrections are off (''vignetting'', false, ''distortion'', false): no change.';
    else,                      what = sprintf('The profile "%s" has no vignetting or distortion data to apply: no change.', lensP.name); end
    [S, pst] = step(S, pst, o, 'Lens', what, t, [], 1, false, []);
  end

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
  % From here on the image is kept sRGB-encoded (e, 0..1): the S-curve, the
  % film LUT and sharpening are all defined on encoded values, so going back
  % to linear light between them would only cost time and precision.
  t = tic;
  mx = max(rgb, [], 3);                                 % brightest channel per pixel
  if strcmpi(o.expose, 'sensor')
    s = 1;  how = 'sensor saturation = white';
  else                                                  % meter on the brightest channel,
    s = pct_all(mx, 0.995);                             % not R, G, B pooled
    how = '99.5th percentile of the brightest channel = white';
    if s > 1                                            % recovered highlights lie above 1: they get the
      s = 1;  how = 'sensor saturation = white (more than 0.5% of the picture is brighter)';   % shoulder below,
    end                                                 % and must not darken everything else
  end
  s  = s / 2^o.ev;
  TL = tone_lut(o.contrast);                            % linear 0..1 -> encoded, S-curve included
  e  = reshape(TL(uint16(rgb * (65534 / s)) + 1), h, w, 3);   % scale, clip to 0..1 and look up, in one go
  % Highlight shoulder: below the knee k nothing changes; from k up to the
  % brightest value W the curve bends smoothly (slope 1 at k) to reach 1 at W,
  % so nothing is hard-clipped. Applied to the brightest channel and the same
  % factor used for R, G, B, so bright colours keep their hue; deeper into the
  % shoulder they fade toward white (as on film), reaching white only at W.
  % Only the pixels above the knee are touched: usually a few percent.
  k = 0.8;  W = max(mx(:)) / s;  nsh = 0;
  if W > 1
    i  = find(mx > k * s);  mi = mx(i) / s;  nsh = numel(i);
    a  = (W - k) / (1 - k);  u = (mi - k) / (W - k);
    f  = k + (1 - k) * a * u ./ (1 + (a - 1) * u);      % where the brightest channel goes
    g  = f ./ mi / s;  d = u .* u;                      % gain for all three; desaturation 0..1
    for c = 0:2
      v = rgb(i + c * h * w) .* g;                      % brightest channel now = f
      e(i + c * h * w) = TL(q16(v + (f - v) .* d));     % move toward grey of the same level
    end
    clear i mi u f g d v;
  end
  clear mx rgb;
  [S, pst] = step(S, pst, o, 'Exposure + tone', sprintf(['Scale so %s (%+g EV). Highlight ' ...
          'shoulder: values from %.2f up to the brightest (%.2f) roll off smoothly ' ...
          'to white instead of clipping, hue kept (%.2f%% of pixels). S-curve ' ...
          '(contrast %.2f) for punch.'], how, o.ev, k, max(W, 1), ...
          100 * nsh / (h * w), o.contrast), t, @() declin(e), sc, false, @to8);

  % ------------------------------------------------------------ 11b film LUT
  if ~isempty(o.lut)
    t = tic;
    [C, N, lo, hi, mono] = cube_load(o.lut);
    e = reshape(e, [], 3);                              % pixels x RGB
    if isequal(lo, [0 0 0]) && isequal(hi, [1 1 1])     % domain -> grid index 1..N
      x = 1 + e * (N - 1);                              % e is already 0..1
    else
      x = 1 + min(max((e - lo) ./ (hi - lo), 0), 1) * (N - 1);
    end
    y  = lut3(C, N, x, mono, strncmpi(o.lutinterp, 'tetra', 5));
    if mono, y = repmat(y, 1, 3); end
    clear x;
    if o.lutmix ~= 1
      y = o.lutmix * y + (1 - o.lutmix) * e;            % blend in sRGB space
    end
    e = reshape(y, h, w, 3);
    clear y;
    [~, ln, le] = fileparts(o.lut);
    [S, pst] = step(S, pst, o, 'Film LUT', sprintf(['3-D LUT %s%s (%d^3%s, %s), strength %.2f, ' ...
            'applied to sRGB-encoded values; S-curve contrast %.2f.'], ln, le, N, ...
            ifelse_str(mono, ', B&W', ''), lower(o.lutinterp), o.lutmix, o.contrast), t, ...
            @() declin(e), sc, false, @to8);
  end

  % ------------------------------------------------------------- 13 sharpen
  t = tic;
  if o.sharpen(1) > 0
    % On sRGB-encoded values (halos look even on dark and light sides), and the
    % same luma correction ADDED to R, G and B: no ratio, so no blow-up in
    % near-black shadows, and colours are not scaled out of range.
    Y = 0.2126 * e(:,:,1) + 0.7152 * e(:,:,2) + 0.0722 * e(:,:,3);
    e = e + o.sharpen(1) * (Y - gblur(Y, o.sharpen(2) / sc));
    clear Y;
  end
  [S, pst] = step(S, pst, o, 'Sharpen', sprintf(['Unsharp mask on sRGB-encoded luma (amount %.2f, ' ...
          'sigma %.1f sensor px), same correction added to R, G, B, to restore edge ' ...
          'contrast.'], o.sharpen(1), o.sharpen(2)), t, @() declin(e), sc, false, @to8);

  % -------------------------------------------------------------- 14 encode
  t = tic;
  if o.bits == 16, out = uint16(e * 65535); else, out = uint8(e * 255); end   % rounds, and clips to the range
  [S, pst] = step(S, pst, o, 'Output encode', sprintf(['Quantise the sRGB-encoded values ' ...
          'to %d bits: %d x %d image ready for %s.'], o.bits, w, h, ...
          ifelse_str(o.bits == 16, 'further editing (TIFF or PNG)', 'screen or JPEG')), t, ...
          @() declin(e), sc, false, @to8);   % (previews are averaged in linear light, then encoded)
  clear e;

  % ------------------------------------------------------------------ result
  saved = '';  tagged = '';
  if isempty(o.save) && nargout == 0                    % nothing asked for: write a JPEG (TIFF for 16 bits)
    [~, base] = fileparts(fname);  o.save = [base ifelse_str(o.bits == 16, '.tif', '.jpg')];
  end
  if ~isempty(o.save)
    saved = tilde_expand(o.save);  [~, ~, ext] = fileparts(saved);
    switch lower(ext)
      case {'.jpg', '.jpeg'}, imwrite(out, saved, 'Quality', 92);
      case {'.tif', '.tiff'}, imwrite(out, saved, 'Compression', 'deflate');
      otherwise,              imwrite(out, saved);  % .png (opts checked the extension)
    end
    tagged = tag_output(saved, fname, ~strcmp(info.decoder, 'tiff'));
    if o.verbose || nargout == 0
      fprintf('   written %s  (%d x %d, %d bits, %s)\n', saved, w, h, o.bits, tagged);
    end
  end
  info = struct('file', fname, 'camera', info.camera, 'decoder', info.decoder, 'cfa', cfa, ...
                'bl', bl, 'wl', wl, 'wb', g_wb, 'wbsrc', src_wb, 'M', M, 'hot', nhot, 'scale', s, ...
                'rot', rot, 'noise', [na nb], 'size', [h w], 'lut', o.lut, 'saved', saved, 'tagged', tagged, 'lens', lensP, ...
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
             'highlights', 'recover', 'nr', [1 1], 'ev', 0, 'expose', 'auto', 'contrast', 0.25, 'sharpen', [0.5 1], ...
             'lens', 'auto', 'lensdb', '', 'focal', [], 'aperture', [], 'fringes', true, 'vignetting', true, 'distortion', true, 'lut', '', 'lutmix', 1, 'lutinterp', 'trilinear', 'bl', [], 'wl', [], 'cfa', [], 'M', [], 'decoder', 'auto', ...
             'rotate', 'auto', 'save', '', 'bits', 8, 'verbose', false, 'preview', [], 'pstate', [], 'onrotate', []);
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
  if ~isnumeric(o.nr) || ~any(numel(o.nr) == [1 2]) || ~all(isfinite(o.nr) & o.nr >= 0)
    error('raw_develop: ''nr'' must be a strength or [colour brightness], 0 = off');
  end
  o.nr = double(o.nr(:)') .* [1 1];                 % one number: both
  if ~(ischar(o.demosaic) && any(strcmpi(o.demosaic, {'edge', 'bilinear', 'half'})))
    error('raw_develop: ''demosaic'' must be ''edge'', ''bilinear'' or ''half''');
  end
  if ~((ischar(o.rotate) && any(strcmpi(o.rotate, {'auto', 'none'}))) || ...
       (isnumeric(o.rotate) && isscalar(o.rotate) && any(o.rotate == [0 90 180 270])))
    error('raw_develop: ''rotate'' must be ''auto'', ''none'', 0, 90, 180 or 270');
  end
  for k = {'fringes', 'vignetting', 'distortion'}
    v = o.(k{1});
    if ~((islogical(v) || isnumeric(v)) && isscalar(v)), error('raw_develop: ''%s'' must be true or false', k{1}); end
    o.(k{1}) = logical(v);
  end
  for k = {'focal', 'aperture'}
    v = o.(k{1});
    if ~(isempty(v) || (isnumeric(v) && isscalar(v) && isfinite(v) && v > 0))
      error('raw_develop: ''%s'' must be a positive number', k{1});
    end
  end
  if ~(ischar(o.lens) && ~isempty(o.lens) && ischar(o.lensdb))
    error('raw_develop: ''lens'' must be ''auto'', ''off'' or the name of a lens; ''lensdb'' a folder');
  end
  if ~(ischar(o.highlights) && any(strcmpi(o.highlights, {'recover', 'clip'})))
    error('raw_develop: ''highlights'' must be ''recover'' or ''clip''');
  end
  if ~(ischar(o.lutinterp) && any(strcmpi(o.lutinterp, {'trilinear', 'tetrahedral'})))
    error('raw_develop: ''lutinterp'' must be ''trilinear'' or ''tetrahedral''');
  end
  if ~(isnumeric(o.bits) && isscalar(o.bits) && any(o.bits == [8 16]))
    error('raw_develop: ''bits'' must be 8 or 16');
  end
  if ~ischar(o.save), error('raw_develop: ''save'' must be a file name'); end
  if ~isempty(o.save)                               % say so before developing, not after
    [~, ~, ext] = fileparts(o.save);
    if ~any(strcmpi(ext, {'.jpg', '.jpeg', '.png', '.tif', '.tiff'}))
      error('raw_develop: ''save'' must end in .jpg, .png or .tif, got ''%s''', o.save);
    end
    if o.bits == 16 && any(strcmpi(ext, {'.jpg', '.jpeg'}))
      error('raw_develop: a JPEG holds 8 bits; for ''bits'', 16 save as .tif or .png');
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

function rgb = demosaic(m, cfa, mode)
  switch lower(mode)
    case 'edge',     rgb = demosaic_edge(m, cfa);
    case 'bilinear', [cR, cG, cB] = cfa_masks(cfa, size(m));  rgb = demosaic_bilinear(m, cR, cG, cB);
    otherwise,       rgb = superpixel(m, cfa);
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

function rgb = demosaic_edge(m, cfa)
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
% Written for speed on 24 million pixels: neighbours are reached with small
% convolutions instead of shifted copies, and "keep between the two
% neighbours" is done on the correction (their mean +- half their difference
% is the same interval).
  [h, w] = size(m);
  ri = [3 2, 1:h, h-1 h-2];  ci = [3 2, 1:w, w-1 w-2];    % pad by 2 with same-colour sites
  mp = m(ri, ci);  i = 3:h+2;  j = 3:w+2;                % the real frame inside the padding
  k3 = ones(3, 1, 'single');  kd = single([1 0 -1]);  ka = single([1 0 1] / 2);  kl = single([-1 0 2 0 -1] / 4);
  t  = mp(i, 2:w+3);                                     % rows of the frame, one more column each side
  dH = abs(conv2(t, kd, 'valid'));  gH = conv2(t, ka, 'valid');   % |left - right|, their mean
  lH = conv2(mp(i, :), kl, 'valid');                     % (2 x centre - 2 left - 2 right) / 4
  t  = mp(2:h+3, j);
  dV = abs(conv2(t, kd', 'valid'));  gV = conv2(t, ka', 'valid');
  lV = conv2(mp(:, j), kl', 'valid');
  clear t;
  hd = dH / 2;  gH = gH + min(max(lH, -hd), hd);         % mean + correction, kept between the neighbours
  hd = dV / 2;  gV = gV + min(max(lV, -hd), hd);
  sH = conv2(k3, k3', dH + 4 * abs(lH), 'same');  sH = sH .* sH + 1e-6;   % change along each direction, squared
  sV = conv2(k3, k3', dV + 4 * abs(lV), 'same');  sV = sV .* sV + 1e-6;
  clear dH dV lH lV hd;
  g = (gH .* sV + gV .* sH) ./ (sH + sV);                % each estimate weighted by 1 / its direction's change
  clear gH gV sH sV;
  rc = [1 1; 1 2; 2 1; 2 2];  cfa = upper(cfa);
  for k = find(cfa == 'G')                               % measured green stays as measured
    g(rc(k,1):2:end, rc(k,2):2:end) = m(rc(k,1):2:end, rc(k,2):2:end);
  end
  % red and blue from their differences to green
  dm = mp - g(ri, ci);  kb = single([1 2 1] / 2);  rgb = zeros(h, w, 3, 'single');  rgb(:, :, 2) = g;
  for c = [1 3]
    k = find(cfa == 'RGB'(c));  z = zeros(h + 4, w + 4, 'single');
    z(rc(k,1):2:end, rc(k,2):2:end) = dm(rc(k,1):2:end, rc(k,2):2:end);   % this colour's differences, zeros between
    z = conv2(kb, kb, z, 'same');                        % spread to every pixel (weights sum to 1 everywhere)
    p = g + z(i, j);
    p(rc(k,1):2:end, rc(k,2):2:end) = m(rc(k,1):2:end, rc(k,2):2:end);    % measured stays as measured
    rgb(:, :, c) = p;
  end
end

function rgb = denoise(rgb, s, na, nb, gain, sc, cfa, mode)
% Noise reduction that takes its strength from the sensor noise of the frame.
%   s          [colour brightness] strengths; 1 = smooth what the noise explains
%   na, nb     sensor noise, variance = na * level + nb (raw_noise.m)
%   gain       what white balance multiplied R, G, B by since then
%   sc, cfa, mode   image scale (2 = half size), colour pattern, demosaic mode
%
% The image is split into brightness Y = (R + 2G + B) / 4 and two colour
% differences, R - Y and B - Y. Each is run through a guided filter (He, Sun
% and Tang): around every pixel the output is a straight-line function of a
% "guide" image, fitted over a small window. Where the window holds nothing
% but noise the fit is flat and the output is the window's average; where it
% holds an edge that stands well above the noise the fit follows it and the
% edge stays. "Well above the noise" is the noise variance expected at that
% brightness, from the sensor's noise model, times the strength squared.
%   brightness  two passes: first guided by the image itself, then guided by
%               that first result, which marks the edges more cleanly.
%   colour      guided by the cleaned brightness and by the colour plane
%               itself, over a window four times as wide: colour noise is
%               coarse, and colour edges mostly sit on brightness edges.
% To be quick, and to reach grain coarser than a few pixels, the work is done
% on reduced copies:
%   brightness  cleaned at half size. Going back to full size, the fine detail
%               the half-size copy cannot hold (image minus enlarged copy) is
%               added back, each pixel weighted by how far the detail around
%               it stands above its own noise. Fitting at half size and
%               stretching the fit instead is quicker still, but lets
%               brightness leak two pixels across hard edges.
%   colour      fitted at quarter size, the fit applied at full size (He and
%               Sun's fast variant). Colour may spread up to four pixels at
%               an edge that has no brightness step.
%
% How much noise the filter will meet depends on the demosaic mode, which
% averages and spreads the noise of single pixels. Rather than derive that for
% each mode, a small patch of sensor-like noise is run through the same
% demosaic and the same steps, and measured.
  E1 = 2;  E2 = 0.7;  ED = 1.5;  EC = 3;            % thresholds, in noise standard deviations
  fl = max(1, 2 / sc);  fc = max(1, 4 / sc / fl);   % brightness grid; colour grid on top of it
  rl = 1;  rc = 2;                                  % window radius on those grids (3x3 and 5x5)
  kk = gain / gain(2);  al = gain(2) * na;  be = gain(2) ^ 2 * nb;   % green now: variance = al * level + be
  xr  = median(rgb(1:17:end));                      % red and blue were multiplied by more than
  rel = sqrt((kk * al * xr + kk .^ 2 * be) / (al * xr + be));   % green: their noise is larger
  st = randn('state');  randn('state', 7);  n = single(randn(512));  randn('state', st);
  rc4 = [1 1; 1 2; 2 1; 2 2];
  for q = 1:4, n(rc4(q,1):2:end, rc4(q,2):2:end) *= rel('RGB' == cfa(q)); end
  n = demosaic(n, cfa, mode);                       % the noise patch, as the filter will meet it
  nY = (n(:,:,1) + 2 * n(:,:,2) + n(:,:,3)) / 4;  n1 = n(:,:,1) - nY;  n2 = n(:,:,3) - nY;
  Y  = (rgb(:,:,1) + 2 * rgb(:,:,2) + rgb(:,:,3)) / 4;
  C1 = rgb(:,:,1) - Y;  C2 = rgb(:,:,3) - Y;
  Yl = shrink(Y, fl);  nYl = shrink(nY, fl);
  N  = al * max(boxmean(Yl, rl), 0) + be;           % noise variance of a green pixel at this brightness
  if s(2) > 0
    v = boxmean(nYl .^ 2, rl) - boxmean(nYl, rl) .^ 2;  vY = mean(v(:));
    [a1, b1]   = gfit(Yl,  Yl,  rl, (E1 * s(2)) ^ 2 * vY * N);   % pass 1
    [na1, nb1] = gfit(nYl, nYl, rl, (E1 * s(2)) ^ 2 * vY);
    Y1 = a1 .* Yl + b1;  nY1 = na1 .* nYl + nb1;
    [a2, b2]   = gfit(Y1,  Yl,  rl, (E2 * s(2)) ^ 2 * vY * N);   % pass 2, guided by pass 1
    [na2, nb2] = gfit(nY1, nYl, rl, (E2 * s(2)) ^ 2 * vY);
    Y2 = a2 .* Y1 + b2;  nY2 = na2 .* nY1 + nb2;
    if fl > 1                                       % back to full size: the cleaned copy, enlarged,
      D  = Y - enlarge(Yl, fl, size(Y));            % plus the fine detail the copy cannot hold,
      nD = nY - enlarge(nYl, fl, size(nY));         % kept where it stands above its own noise
      U  = enlarge(Y2, fl, size(Y));
      v  = boxmean(D .* D, 1);  vD = boxmean(nD .* nD, 1);  vD = mean(vD(:));
      Y  = U + boxmean(v ./ (v + (ED * s(2)) ^ 2 * vD * (al * max(U, 0) + be)), 1) .* D;
      clear D U v;
    else
      Y = Y2;
    end
    Yl = Y2;  nYl = nY2;
    clear a1 b1 a2 b2 Y1;
  end
  if s(1) > 0
    f  = fl * fc;  Yc = shrink(Yl, fc);  nYc = shrink(nYl, fc);  Nc = shrink(N, fc);
    mI = boxmean(Yc, rc);  v = boxmean(nYc .^ 2, rc) - boxmean(nYc, rc) .^ 2;
    sII = boxmean(Yc .* Yc, rc) - mI .* mI + max(mean(v(:)), 1e-4) * Nc;
    for c = 1:2
      if c == 1, p = C1;  np = shrink(n1, f); else, p = C2;  np = shrink(n2, f); end
      v   = boxmean(np .^ 2, rc) - boxmean(np, rc) .^ 2;
      pl  = shrink(p, f);  mp = boxmean(pl, rc);
      sIp = boxmean(Yc .* pl, rc) - mI .* mp;
      spp = max(boxmean(pl .* pl, rc) - mp .* mp, 0);  ep = (EC * s(1)) ^ 2 * mean(v(:)) * Nc;
      dt  = sII .* (spp + ep) - sIp .* sIp;         % fit p = a1 * Y + a2 * p + b
      a1  = ep .* sIp ./ dt;  a2 = (sII .* spp - sIp .* sIp) ./ dt;
      b   = mp - a1 .* mI - a2 .* mp;
      p   = enlarge(boxmean(a1, rc), f, size(Y)) .* Y + enlarge(boxmean(a2, rc), f, size(Y)) .* p + ...
            enlarge(boxmean(b, rc), f, size(Y));
      if c == 1, C1 = p; else, C2 = p; end
    end
    clear p pl mp sIp spp dt a1 a2 b;
  end
  R = Y + C1;  B = Y + C2;                              % invert the split
  rgb = cat(3, R, (4 * Y - R - B) / 2, B);
end

function [A, B] = gfit(I, p, r, ep)                 % guided filter: fit p = a * I + b in every window,
  mI = boxmean(I, r);  mp = boxmean(p, r);          % then average the fits that cover each pixel
  a  = (boxmean(I .* p, r) - mI .* mp) ./ (max(boxmean(I .* I, r) - mI .* mI, 0) + ep);
  A  = boxmean(a, r);  B = boxmean(mp - a .* mI, r);
end

function y = boxmean(x, r)                          % mean over (2r+1) x (2r+1) pixels
  n = 2 * r + 1;  k = ones(n, 1, 'single');
  y = conv2(k, k', x, 'same') / n ^ 2;
  c = single(n ./ (r + (1:r)));                     % rows and columns at the border saw fewer
  y(1:r, :) .*= c';  y(end:-1:end-r+1, :) .*= c';  y(:, 1:r) .*= c;  y(:, end:-1:end-r+1) .*= c;
end

function y = shrink(x, f)                           % f x f block means (the last block repeats the edge)
  if f == 1, y = x; return; end
  [h, w] = size(x);  H = f * ceil(h / f);  W = f * ceil(w / f);
  if H ~= h || W ~= w, x = x(min(1:H, h), min(1:W, w)); end
  y = x(1:f:end, :);  for i = 2:f, y = y + x(i:f:end, :); end
  x = y;  y = x(:, 1:f:end);  for i = 2:f, y = y + x(:, i:f:end); end
  y = y / f ^ 2;
end

function y = enlarge(x, f, sz)                      % back to sz, bilinear
  if f == 1, y = x; return; end
  [h, w] = size(x);  x = x([1, 1:h, h], [1, 1:w, w]);
  g = single([1, 2 * ones(1, f - 1), 1] / (2 * f));
  y = conv2(g, g, kron(x, ones(f, 'single')), 'same');
  y = y(f + (1:sz(1)), f + (1:sz(2)));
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

function v = pct_all(x, p)                          % percentile of every pixel: no sampling, so the
  v = double(nth_element(x(:), max(1, ceil(p * numel(x)))));   % answer does not depend on how the frame is turned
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

function how = tag_output(file, raw, hasmeta)
% Say in the file that its colours are sRGB, and carry over what the camera
% recorded about the shot. A PNG gets its sRGB and gamma chunks written here
% (13 and 16 bytes after the header; the checksums are fixed because the
% contents are). JPEG and TIFF keep such notes in EXIF, which needs exiftool;
% without it they stay untagged, which nearly all software reads as sRGB.
  how = 'untagged';  [~, ~, ext] = fileparts(file);
  if strcmpi(ext, '.png')
    f = fopen(file, 'r');  d = fread(f, Inf, 'uint8=>uint8')';  fclose(f);
    if isempty(strfind(char(d(1:min(end, 4096))), 'sRGB'))      % not there yet
      c = uint8([0 0 0 1, 'sRGB', 0, 174 206 28 233, ...        % rendering intent 0 (perceptual)
                 0 0 0 4, 'gAMA', 0 0 177 143, 11 252 97 5]);   % gamma 1/2.2 for readers that ignore sRGB
      f = fopen(file, 'w');  fwrite(f, [d(1:33), c, d(34:end)], 'uint8');  fclose(f);
    end
    how = 'tagged sRGB';
  end
  if ~have_cmd('exiftool'), return; end
  cmd = 'exiftool -q -q -overwrite_original -n -ColorSpace=1';
  if hasmeta                                        % named tags only: not the raw file's orientation
    cmd = [cmd ' -TagsFromFile ' shq(raw) ' -Make -Model -LensModel -DateTimeOriginal -CreateDate' ...
               ' -ExposureTime -FNumber -ISO -FocalLength'];    % (the picture is upright already)
  end
  if system([cmd ' ' shq(file) ifelse_str(ispc(), ' >nul 2>&1', ' >/dev/null 2>&1')]) == 0
    how = ['tagged sRGB' ifelse_str(hasmeta, ', camera data copied', '')];
  end
end

function ok = have_cmd(cmd)                         % is a program on the PATH?
  if ispc(), [st, ~] = system(sprintf('where %s >nul 2>&1', cmd));
  else,      [st, ~] = system(sprintf('command -v %s >/dev/null 2>&1', cmd)); end
  ok = st == 0;
end

function q = shq(s)                                 % quote a path for the system shell
  if ispc(), q = ['"' s '"']; else, q = ['''' strrep(s, '''', '''\''''') '''']; end
end

function L = tone_lut(a)                            % index 1..65535 (linear 0..1) -> sRGB-encoded 0..1,
  e = srgb_enc((0:65534)' / 65534);                 % with the S-curve, which is defined on encoded values
  L = single(e - a * sin(2 * pi * e) / (2 * pi));
end

function x = declin(e)                              % sRGB-encoded -> linear, for the previews
  x = reshape(srgb_dec_lut()(q16(e)), size(e));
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

function y = lut3(C, N, x, mono, tetra)            % 3-D LUT lookup
% x: pixels x 3 grid coordinates (1..N). A colour falls into one small cube of
% the grid, between 8 stored colours.
%   trilinear    mixes all 8, by distance along each axis.
%   tetrahedral  cuts the cube into 6 pyramids that all share the diagonal
%                from its darkest to its lightest corner, and mixes the 4
%                corners of the one the colour is in. Which one: the order of
%                the three fractions. Fewer look-ups, so about 30% faster.
% Works in chunks of 16k pixels: small enough to stay in CPU cache (measured
% 2x faster than 1M-pixel chunks) and keeps memory bounded.
  T = reshape(C, 3, []).';                          % N^3 x 3, row = r + N(g-1) + N^2(b-1)
  if mono, T = T(:, 1); end
  np = rows(x);  y = zeros(np, columns(T), 'single');  cs = 2^14;  st = [1; N; N^2];
  for s = 1:cs:np
    j  = s:min(s + cs - 1, np);
    i0 = min(floor(x(j,:)), N - 1);  f = x(j,:) - i0;
    b0 = double(i0(:,1) + N * (i0(:,2) - 1) + N^2 * (i0(:,3) - 1));
    if tetra
      [f1, i1] = max(f, [], 2);  [f3, i3] = min(f, [], 2);     % largest and smallest fraction, and
      i3(i3 == i1) = 3;  i1(f1 == f3) = 1;                     % their axes (all three equal: any two)
      f2 = sum(f, 2) - f1 - f3;
      y(j,:) = (1 - f1) .* T(b0, :) + (f1 - f2) .* T(b0 + st(i1), :) + ...      % step along the largest,
               (f2 - f3) .* T(b0 + (1 + N + N^2) - st(i3), :) + ...             % then the middle,
               f3 .* T(b0 + 1 + N + N^2, :);                                    % then the smallest
      continue;
    end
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
