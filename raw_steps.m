function [out, S] = raw_steps(fname, varargin)
% RAW_STEPS  Develop a Bayer raw file step by step and show the image after
% each step of the pipeline (decode ... output encoding).
%
%   raw_steps('AAA_2641.NEF')                       % all steps on one page, in the browser
%   raw_steps('PB200163.ORF', 'lut', 'kodak_portra_400.cube')
%   [out, S] = raw_steps('AAA_2641.NEF', 'mode', 'grid')
%   raw_steps('AAA_2641.NEF', 'roi', [1800 2600 500 700])   % every step as a 1:1 crop
%   raw_steps('mosaic.tif', 'cfa', 'RGGB', 'bl', 0, 'wl', 16383, 'M', M)
%
% The developing itself is done by raw_develop.m: raw_steps calls it and keeps a
% preview of every step. All of raw_develop's options work here and mean the
% same ('wb', 'hot', 'nr', 'ev', 'contrast', 'sharpen', 'lut', 'lutmix', ...:
% see  help raw_develop). One default differs: raw_steps demosaics at half size
% ('demosaic', 'half') to keep the previews quick; pass 'demosaic', 'edge' (or
% 'bilinear') for full size.
%
% Raw input (NEF, ORF, ... any Bayer raw) is read by raw_read.m, through
% LibRaw's command-line tools or, if those are not installed, dcraw. The frame
% is turned upright as the camera recorded, as a step of its own right after
% decoding ('rotate', 'none' keeps sensor orientation).
% Lens corrections ('lens', default 'auto') need the lensfun database and
% mostly exiftool; without them those steps say so and change nothing.
% TIFF input: a mosaic made with  dcraw -D -4 -T -t 0. Pass 'bl', 'wl', 'cfa'
% and optionally 'M', 'wb'.
%
% Options of raw_steps itself (name, value; names are case-insensitive):
%   'mode'      'html' (default: scrollable page <name>_steps/index.html in the
%               current folder, opened in the browser; hold the mouse on an
%               image to see the previous step) | 'step' (key to advance) |
%               'grid' | 'none'
%   'open'      false: in 'html' mode write the page but do not open the browser
%   'roi'       [row col height width] in pixels of the upright frame: previews
%               are 1:1 crops
%   'pw'        preview width in pixels when no roi (default 1200); previews
%               are reduced by block averaging in linear light
%   'detail'    without 'roi', every step also gets a detail crop at full
%               pixel size, so hot pixels, noise reduction and sharpening
%               are visible: 'auto' (default: the region with the most
%               edges) | [row col height width] in pixels of the upright
%               frame | 'off'
%
% out : final 8-bit sRGB image (full size of the chosen demosaic)
% S   : struct array per step: name, what, time (processing only, without
%       the preview), img (8-bit preview), crop (8-bit detail crop or [])

  % split the options: raw_steps' own, and the rest for raw_develop
  o = struct('mode', 'html', 'open', true, 'roi', [], 'pw', 1200, 'detail', 'auto');
  if mod(numel(varargin), 2), error('raw_steps: options must be name, value pairs'); end
  fn = fieldnames(o);  rest = {};  demosaic = 'half';
  for i = 1:2:numel(varargin)
    j = [];  if ischar(varargin{i}), j = find(strcmpi(fn, varargin{i}), 1); end
    if ~isempty(j), o.(fn{j}) = varargin{i + 1};
    else
      rest(end + (1:2)) = varargin(i:i + 1);
      if ischar(varargin{i}) && strcmpi(varargin{i}, 'demosaic'), demosaic = varargin{i + 1}; end
    end
  end
  if ~(ischar(o.mode) && any(strcmpi(o.mode, {'html', 'step', 'grid', 'none'})))
    error('raw_steps: ''mode'' must be ''html'', ''step'', ''grid'' or ''none''');
  end
  if isempty(o.detail), o.detail = 'off'; end
  if ~((ischar(o.detail) && any(strcmpi(o.detail, {'auto', 'off'}))) || ...
       (isnumeric(o.detail) && numel(o.detail) == 4 && all(o.detail >= 1)))
    error('raw_steps: ''detail'' must be ''auto'', ''off'' or [row col height width]');
  end
  if ~isempty(o.roi) && ~(isnumeric(o.roi) && numel(o.roi) == 4 && all(o.roi >= 1))
    error('raw_steps: ''roi'' must be [row col height width]');
  end
  o.msz = [];                                           % size of the upright frame, set at the first preview
  o.rot = 0;  o.ncall = 0;                              % quarter turns clockwise; previews made so far
  o.msz0 = [];  o.roi0 = [];  o.detail0 = [];           % the same things for the frame before it is turned
  o.sc0 = 1 + (ischar(demosaic) && strcmpi(demosaic, 'half'));   % sensor px per output px

  [out, ~, S, o] = raw_develop(fname, 'demosaic', 'half', rest{:}, ...
                               'verbose', true, 'preview', @prev, 'pstate', o, 'onrotate', @onrot);
  show(S, fname, o);
  if nargout == 0, clear out; end
end

% ======================================================================
function q = shq(s)                                 % quote a path for the system shell
  if ispc()
    q = ['"' s '"'];                                % cmd.exe; Windows paths cannot contain "
  else
    q = ['''' strrep(s, '''', '''\''''') ''''];     % POSIX sh
  end
end

function o = onrot(o, k)                            % raw_develop: the frame will be turned k quarter turns
  o.rot = k;
end

function [p, c, o] = prev(o, img, sc, ismosaic, fn) % crop or reduce, then convert
% Called by raw_develop after every step. o: raw_steps' options, handed back
% because the first call fills in the frame size and the detail region.
% p: the preview (1:1 crop if 'roi', else the whole frame reduced to 'pw').
% c: 1:1 detail crop shown next to a whole-frame preview ([] if none).
% 'roi' and 'detail' are in pixels of the upright frame. The first preview is
% of the frame as decoded, before it is turned, so the same region is looked
% up there in its unturned position (roi0, detail0).
  o.ncall = o.ncall + 1;
  roi = o.roi;  detail = o.detail;
  if o.ncall == 1                                   % the mosaic as decoded
    o.msz0 = size(img);  o.msz = o.msz0;
    if mod(o.rot, 2), o.msz = o.msz0([2 1]); end
    back = mod(4 - o.rot, 4);                       % from the upright frame back to the decoded one
    if ~isempty(o.roi)
      o.detail = [];  o.roi0 = turnrect(o.roi, back, o.msz);        % roi previews are 1:1 already
    elseif ischar(o.detail) && strcmpi(o.detail, 'off')
      o.detail = [];
    elseif ischar(o.detail)                         % 'auto': most detailed region,
      o.detail0 = pick_detail(img, 256 * o.sc0, 384 * o.sc0);       % 256 x 384 output pixels
      o.detail  = turnrect(o.detail0, o.rot, o.msz0);
    else
      o.detail0 = turnrect(o.detail, back, o.msz);
    end
    roi = o.roi0;  detail = o.detail0;
  end
  c = [];
  if ~isempty(roi)
    p = fn(crop1(img, roi, sc, ismosaic));
    return;
  end
  f = max(1, floor(size(img, 2) / o.pw));
  if ismosaic && f > 1                              % average same-colour sites: CFA stays visible
    g  = ceil(f / 2);                               % block size per CFA plane
    h2 = floor(size(img, 1) / (2 * g));  w2 = floor(size(img, 2) / (2 * g));
    p  = zeros(2 * h2, 2 * w2, 'single');
    for i = 1:2
      for j = 1:2
        p(i:2:end, j:2:end) = boxdown(img(i:2:end, j:2:end), g);
      end
    end
  else
    p = boxdown(img, f);
  end
  p = fn(p);
  if ~isempty(detail), c = fn(crop1(img, detail, sc, ismosaic)); end
end

function q = turnrect(r, k, sz)                     % a region after its image is turned
% r = [row col height width] in an image of size sz; q: the same region once
% the image has been turned k quarter turns clockwise.
  H = sz(1);  W = sz(2);
  switch mod(k, 4)
    case 0, q = r;
    case 1, q = [r(2), H - r(1) - r(3) + 2, r(4), r(3)];
    case 2, q = [H - r(1) - r(3) + 2, W - r(2) - r(4) + 2, r(3), r(4)];
    case 3, q = [W - r(2) - r(4) + 2, r(1), r(4), r(3)];
  end
end

function p = crop1(img, roi, sc, ismosaic)          % roi = [row col h w], sensor px
  r = round(roi / sc);  r(1:2) = max(r(1:2), 1);
  if ismosaic, r(1:2) = 2 * floor((r(1:2) - 1) / 2) + 1; end   % keep the CFA phase
  rr = r(1):min(r(1) + r(3) - 1, size(img, 1));
  cc = r(2):min(r(2) + r(4) - 1, size(img, 2));
  if isempty(rr) || isempty(cc)
    error('raw_steps: region [%s] is outside the %d x %d sensor area', ...
          num2str(roi), size(img, 2) * sc, size(img, 1) * sc);
  end
  p = img(rr, cc, :);
end

function r = pick_detail(m, dh, dw)                 % region with the most edges
% Sum of brightness differences between neighbouring 8x8-pixel blocks (8x8
% averages out the CFA pattern), over every dh x dw window; take the maximum.
  s  = 8;
  dh = min(dh, 2 * floor(rows(m) / 2));  dw = min(dw, 2 * floor(columns(m) / 2));
  L  = boxdown(m, s);
  bh = max(1, round(dh / s));  bw = max(1, round(dw / s));
  if rows(L) <= bh + 1 || columns(L) <= bw + 1      % image hardly bigger than the window
    r = [1 1 dh dw];  return;
  end
  g  = abs(diff(L(:, 1:end-1), 1, 1)) + abs(diff(L(1:end-1, :), 1, 2));
  I  = zeros(rows(g) + 1, columns(g) + 1);          % integral image: fast window sums
  I(2:end, 2:end) = cumsum(cumsum(double(g), 1), 2);
  E  = I(bh+1:end, bw+1:end) - I(1:end-bh, bw+1:end) - I(bh+1:end, 1:end-bw) + I(1:end-bh, 1:end-bw);
  [~, i] = max(E(:));  [ri, ci] = ind2sub(size(E), i);
  r = [(ri - 1) * s + 1, (ci - 1) * s + 1, dh, dw];
  r(1) = min(r(1), rows(m) - dh + 1);  r(2) = min(r(2), columns(m) - dw + 1);
end

function p = boxdown(x, f)                          % mean of f x f blocks (linear light)
  if f <= 1, p = x; return; end
  [h, w, c] = size(x);  h2 = floor(h / f);  w2 = floor(w / f);
  x = single(x(1:h2 * f, 1:w2 * f, :));
  x = reshape(x, f, h2, f, w2, c);
  p = reshape(sum(sum(x, 1), 3), h2, w2, c) / f^2;
end

function show(S, fname, o)
  n = numel(S);
  switch lower(o.mode)
    case 'html'
      write_html(S, fname, o);
    case 'grid'
      figure;
      for k = 1:n
        nc = ceil(sqrt(n));                         % grid sized to the number of steps
        subplot(ceil(n / nc), nc, k);  imshow(S(k).img);
        title(sprintf('%d %s', k, S(k).name), 'FontSize', 8);
      end
    case 'step'
      figure;
      for k = 1:n
        clf;
        if ~isempty(S(k).crop)                      % whole frame + 1:1 detail
          subplot(1, 3, 3);  imshow(S(k).crop);  title('1:1 detail', 'FontSize', 9);
          subplot(1, 3, [1 2]);
        end
        imshow(S(k).img);
        title({sprintf('%s   %d/%d  %s', fname, k, n, S(k).name), S(k).what}, ...
              'Interpreter', 'none', 'FontSize', 9);
        drawnow;
        if k < n
          fprintf('   [step %d/%d] press any key for the next step...\n', k, n);
          pause;
        end
      end
  end
end

function write_html(S, fname, o)                   % scrollable page, one image per step
  detail = o.detail;  msz = o.msz;  openit = o.open;
  [~, base] = fileparts(fname);
  d = [base '_steps'];
  if ~exist(d, 'dir'), mkdir(d); end
  esc = @(t) strrep(strrep(strrep(t, '&', '&amp;'), '<', '&lt;'), '>', '&gt;');
  box = '';  box0 = '';  note = '';  cap = '';
  if ~isempty(detail)                               % where the detail crop sits, in %% of the frame
    mkbox = @(d, z) sprintf('<div class="box" style="left:%.3f%%;top:%.3f%%;width:%.3f%%;height:%.3f%%"></div>', ...
                            100 * (d(2) - 1) / z(2), 100 * (d(1) - 1) / z(1), 100 * d(4) / z(2), 100 * d(3) / z(1));
    box = mkbox(detail, msz);  box0 = mkbox(o.detail0, o.msz0);     % box0: on the frame before it is turned
    note = [' Under each whole-frame view is a detail crop of the yellow box at full ' ...
            'pixel size, where fine changes (hot pixels, noise, sharpening) are visible.'];
    cap  = sprintf('Detail: rows %d-%d, columns %d-%d of the upright frame, every pixel shown', detail(1), ...
                   detail(1) + detail(3) - 1, detail(2), detail(2) + detail(4) - 1);
  end
  f = fopen(fullfile(d, 'index.html'), 'w');
  if f < 0, error('raw_steps: cannot write %s', fullfile(pwd, d, 'index.html')); end
  unwind_protect                                    % file is closed even if imwrite fails
    fprintf(f, ['<!DOCTYPE html><html><head><meta charset="utf-8">' ...
      '<meta name="viewport" content="width=device-width,initial-scale=1"><title>%s steps</title>\n' ...
      '<style>body{background:#2b2b2b;color:#ddd;font:15px/1.5 sans-serif;margin:0 auto;' ...
      'max-width:1400px;padding:16px}nav{position:sticky;top:0;background:#2b2b2b;' ...
      'padding:8px 0;border-bottom:1px solid #444;z-index:1}nav a{color:#9cf;margin-right:10px;' ...
      'text-decoration:none;white-space:nowrap}h2{margin:28px 0 4px;font-weight:500;scroll-margin-top:70px}' ...
      'p{margin:0 0 8px;color:#aaa}img{width:100%%;image-rendering:pixelated;cursor:pointer;' ...
      'display:block;-webkit-touch-callout:none;-webkit-user-select:none;user-select:none}' ...
      '.t{color:#777}.full{position:relative}.box{position:absolute;border:2px solid #fc3;' ...
      'box-sizing:border-box;pointer-events:none}.det{margin-top:8px}' ...
      'img.crop{width:auto;max-width:100%%}.det span{color:#fc3;font-size:13px}' ...
      '</style></head><body>\n<h1>%s</h1>\n' ...
      '<p>Scroll through the steps. Hold the mouse button on an image (or press and hold ' ...
      'it on a touch screen) to see the previous step in its place; release to return.%s</p>\n<nav>'], ...
      esc(base), esc(fname), note);
    for k = 1:numel(S)
      fprintf(f, '<a href="#s%d">%d %s</a> ', k, k, esc(S(k).name));   % space: lets the bar wrap
    end
    fprintf(f, '</nav>\n');
    for k = 1:numel(S)
      png = sprintf('s%02d.png', k);
      imwrite(S(k).img, fullfile(d, png));
      prv = sprintf('s%02d.png', max(k - 1, 1));
      fprintf(f, ['<h2 id="s%d">%d. %s <span class="t">(%.2f s)</span></h2><p>%s</p>' ...
        '<div class="full"><img src="%s" data-prev="%s" alt="%s">%s</div>\n'], k, k, ...
        esc(S(k).name), S(k).time, esc(S(k).what), png, prv, esc(S(k).name), ...
        ifelse_str(isempty(S(k).crop), '', ifelse_str(k == 1, box0, box)));
      if ~isempty(S(k).crop)
        imwrite(S(k).crop, fullfile(d, sprintf('c%02d.png', k)));
        fprintf(f, ['<div class="det"><img class="crop" src="c%02d.png" data-prev="c%02d.png" ' ...
          'alt="%s detail"><span>%s</span></div>\n'], k, max(k - 1, 1), esc(S(k).name), cap);
      end
    end
    % Mouse: swap at once while the button is held. Touch: swap only after a
    % 250 ms press without moving, so a normal swipe still scrolls the page
    % (the browser sends pointercancel when it starts scrolling).
    fprintf(f, ['<script>document.querySelectorAll("img").forEach(i=>{' ...
      'const a=i.src,b=i.dataset.prev;let tm=0,x0=0,y0=0;(new Image).src=b;' ...
      'const on=()=>{i.src=b},off=()=>{clearTimeout(tm);tm=0;i.src=a};' ...
      'i.addEventListener("pointerdown",e=>{if(e.pointerType==="mouse"){' ...
      'if(e.button===0){e.preventDefault();on()}}' ...
      'else{x0=e.clientX;y0=e.clientY;tm=setTimeout(on,250)}});' ...
      'i.addEventListener("pointermove",e=>{if(tm&&Math.hypot(e.clientX-x0,e.clientY-y0)>10)off()});' ...
      '["pointerup","pointercancel","pointerleave"].forEach(t=>i.addEventListener(t,off));' ...
      'i.addEventListener("contextmenu",e=>e.preventDefault());' ...
      'i.addEventListener("dragstart",e=>e.preventDefault())});' ...
      ... % detail crops: enlarge by a whole number so every pixel stays a crisp square
      'document.querySelectorAll("img.crop").forEach(i=>{const z=()=>{' ...
      'const w=i.naturalWidth,c=i.parentElement.clientWidth;' ...
      'if(w)i.style.width=Math.max(1,Math.floor(c/w))*w+"px"};' ...
      'i.complete?z():i.addEventListener("load",z,{once:true})});' ...
      '</script></body></html>\n']);
  unwind_protect_cleanup
    fclose(f);
  end_unwind_protect
  page = fullfile(pwd, d, 'index.html');
  fprintf('   steps written to %s\n', page);
  if ~openit
    % the caller opens the page itself
  elseif ispc()
    system(sprintf('start "" %s', shq(page)));     % returns at once
  else
    if ismac(), cmd = 'open'; else, cmd = 'xdg-open'; end
    system(sprintf('%s %s >/dev/null 2>&1 &', cmd, shq(page)));
  end
end

function s = ifelse_str(c, a, b)
  if c, s = a; else, s = b; end
end
