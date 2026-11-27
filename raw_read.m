function [m, info] = raw_read(fname, decoder)
% RAW_READ  Read the sensor data of a Bayer raw file (NEF, ORF, ...).
%
%   [m, info] = raw_read('AAA_2641.NEF')
%   [m, info] = raw_read('PB200163.ORF', 'libraw')      % 'auto' | 'libraw' | 'dcraw'
%
% m    : the mosaic, uint16, visible sensor area, sensor orientation (never
%        rotated), in-camera storage curve undone, black level NOT subtracted.
% info : struct with
%   decoder  'libraw' | 'dcraw' | 'tiff'
%   camera   make and model, '' if unknown
%   cfa      2x2 colour pattern, row by row, e.g. 'RGGB'
%   bl       black level (scalar; mean of blc when they differ)
%   blc      black level of the R, G (first row), B, G (second row) sites
%   wl       white level: sensor values at or above it are clipped
%   mul      as-shot white balance [R G B], [] if the file has none
%   M        3x3 camera RGB -> linear sRGB, applied after white balance, [] if none
%   rot      degrees to turn the frame clockwise to make it upright (0, 90, 180
%            or 270), as the camera recorded; [] if not known (dcraw, TIFF)
%   shot     what the file says about the lens and the exposure, for lens
%            corrections (raw_lens.m): lens (names, cell array), focal (mm),
%            aperture (f-number), distance (focus, m), make, model, crop
%            (crop factor); each empty if not known. exiftool, if installed,
%            fills in what the decoder does not report.
%   note     where bl, wl, mul and M came from (one line each)
%
% Decoders:
%   libraw : LibRaw's command-line samples, unprocessed_raw and raw-identify
%            (Debian/Ubuntu: apt install libraw-bin; macOS: brew install libraw).
%            Knows recent cameras (e.g. the OM-5), reads everything from the file.
%   dcraw  : dcraw 9.x. Last updated in 2018: newer cameras fail. No colour matrix.
%   tiff   : a .tif made with  dcraw -D -4 -T -t 0  (nothing but the mosaic is
%            known: cfa 'RGGB', black 0, white 16383 are assumptions).
% 'auto' uses libraw when installed, else dcraw.

  if nargin < 2 || isempty(decoder), decoder = 'auto'; end
  fname = tilde_expand(fname);
  if ~exist(fname, 'file')
    error('raw_read: file not found: %s   (current folder: %s)', fname, pwd);
  end
  [~, ~, ext] = fileparts(fname);
  if any(strcmpi(ext, {'.tif', '.tiff'}))
    m = imread(fname);
    if ndims(m) > 2, error('raw_read: %s is not a single-channel mosaic', fname); end
    info = struct('decoder', 'tiff', 'camera', '', 'cfa', 'RGGB', 'bl', 0, 'blc', [0 0 0 0], ...
                  'wl', 16383, 'mul', [], 'M', [], 'rot', [], 'shot', shot_info('', ''), ...
                  'note', {{'TIFF input: cfa, black and white level are assumptions'}});
    return;
  end
  switch lower(decoder)
    case 'auto'
      if have('unprocessed_raw') && have('raw-identify'), decoder = 'libraw';
      elseif have('dcraw'), decoder = 'dcraw';
      else
        error(['raw_read: no raw decoder found. Install LibRaw''s tools (apt install libraw-bin / ' ...
               'brew install libraw) or dcraw, and make sure they are on the PATH.']);
      end
    case {'libraw', 'dcraw'}
      decoder = lower(decoder);
    otherwise
      error('raw_read: decoder must be ''auto'', ''libraw'' or ''dcraw''');
  end
  if strcmp(decoder, 'libraw'), [m, info] = read_libraw(fname);
  else,                         [m, info] = read_dcraw(fname); end
  if numel(info.cfa) ~= 4 || nnz(info.cfa == 'R') ~= 1 || nnz(info.cfa == 'G') ~= 2 || nnz(info.cfa == 'B') ~= 1
    error('raw_read: %s: colour pattern ''%s'' is not a 2x2 Bayer pattern', fname, info.cfa);
  end
  % sanity check of the pattern: the two green sites see the same light
  mm = double(m(1:2*floor(end/2), 1:2*floor(end/2)));
  s  = @(i, j) mm(i:16:end, j:16:end);
  dg = [mean(abs(s(1,1) - s(2,2))(:)), mean(abs(s(1,2) - s(2,1))(:))];   % the two diagonals
  isg = info.cfa([1 4]) == 'G';                     % green on the main diagonal?
  if (all(isg) && dg(1) > dg(2)) || (~any(isg) && dg(2) > dg(1))
    warning('raw_read: %s: the data do not look like pattern %s (the green sites disagree)', fname, info.cfa);
  end
end

% ======================================================================
function [m, info] = read_libraw(f)
  [st, txt] = system(sprintf('raw-identify -v %s 2>&1', shq(f)));
  if st ~= 0 || isempty(regexp(txt, 'Filter pattern', 'once'))
    error('raw_read: raw-identify cannot read %s%s', f, msg_tail(txt));
  end
  note = {};
  cam = regexp(txt, 'Normalized Make/Model: =([^=]*)=', 'tokens', 'once');
  if isempty(cam), cam = {''}; end
  p = regexp(txt, 'Filter pattern:\s*([A-Za-z]+)', 'tokens', 'once');
  cfa = upper(p{1});
  if numel(cfa) >= 16 && ~strcmp(cfa(1:4), cfa(5:8))
    error('raw_read: %s: colour pattern %s is not a 2x2 Bayer pattern', f, cfa);
  end
  cfa = cfa(1:min(4, end));
  % black level: per colour (R G B G2); LibRaw prints the line only when it is not zero
  blc = [0 0 0 0];
  t = regexp(txt, 'cblack\[0 \.\. 3\]:\s*([\d. ]+)', 'tokens', 'once');
  if ~isempty(t), v = sscanf(t{1}, '%f')';  if numel(v) >= 4, blc = v(1:4); end, end
  note{end+1} = sprintf('black level %s: from the file (LibRaw)', mat2str(blc));
  % white balance as shot
  mul = [];
  t = regexp(txt, 'As shot\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)', 'tokens', 'once');
  if ~isempty(t)
    mul = str2double(t)(:)';
    if any(~isfinite(mul)) || any(mul <= 0), mul = []; end
  end
  if isempty(mul), note{end+1} = 'white balance: none in the file';
  else,            note{end+1} = 'white balance: as shot, from the maker notes'; end
  % colour matrix: LibRaw's own (built from its camera table), else the camera's
  M = getmat(txt, 'Camera2RGB matrix[^\n]*\n');  src = 'LibRaw camera table';
  if isempty(M) || isequal(M, eye(3)) || ~any(M(:))
    M = getmat(txt, 'camRGB -> sRGB Matrix:\s*\n');  src = 'maker notes';
  end
  if isempty(M) || isequal(M, eye(3)) || ~any(M(:))
    M = [];  note{end+1} = 'colour matrix: none available';
  else
    note{end+1} = ['colour matrix: ' src];
  end
  % the mosaic: unprocessed_raw writes <file>.pgm beside its input, so give it a link in a temp folder
  d = tempname();  mkdir(d);
  [~, ~, ext] = fileparts(f);  in = fullfile(d, ['in' ext]);
  unwind_protect
    if ispc(), copyfile(f, in);
    else, system(sprintf('ln -s %s %s', shq(make_absolute_filename(f)), shq(in))); end
    [st, out] = system(sprintf('unprocessed_raw %s 2>&1', shq(in)));
    tf = [in '.pgm'];
    if st ~= 0 || ~exist(tf, 'file')
      error('raw_read: unprocessed_raw failed on %s%s', f, msg_tail(out));
    end
    raw = read_pgm16(tf);
  unwind_protect_cleanup
    confirm_recursive_rmdir(false, 'local');  rmdir(d, 's');
  end_unwind_protect
  sz = regexp(out, 'Image size:\s*(\d+)x(\d+)', 'tokens', 'once');
  mg = regexp(out, 'Margins:\s*top=(\d+),\s*left=(\d+)', 'tokens', 'once');
  if isempty(sz) || isempty(mg), error('raw_read: cannot read the image size from unprocessed_raw%s', msg_tail(out)); end
  w = str2double(sz{1});  h = str2double(sz{2});  top = str2double(mg{1});  left = str2double(mg{2});
  if top + h > rows(raw) || left + w > columns(raw)
    error('raw_read: %s: visible area %dx%d at (%d,%d) does not fit the %dx%d raw frame', f, w, h, left, top, columns(raw), rows(raw));
  end
  m = raw(top + (1:h), left + (1:w));               % drop the masked border
  % white level: the camera's own linearity limit if it gives one, else from the bit depth
  t  = regexp(txt, 'Highlight linearity limits:\s*([\d. ]+)', 'tokens', 'once');
  lm = 0;  if ~isempty(t), lm = max(sscanf(t{1}, '%f')); end
  if lm > 0
    wl = lm;  note{end+1} = sprintf('white level %d: the camera''s linearity limit (maker notes)', wl);
  else
    wl = 2 ^ ceil(log2(double(max(m(:))) + 1)) - 1;
    note{end+1} = sprintf('white level %d: guessed from the largest value in the frame (pass ''wl'' if wrong)', wl);
  end
  % orientation: LibRaw's flip code, as in dcraw -t (0 none, 3 = 180, 5 = 90 counter-clockwise, 6 = 90 clockwise)
  rot = [];
  t = regexp(txt, 'Image flip:\s*(\d+)', 'tokens', 'once');
  if ~isempty(t)
    k = find(str2double(t{1}) == [0 6 3 5]);        % -> 0, 90, 180, 270 degrees clockwise
    if ~isempty(k), rot = 90 * (k - 1); end
  end
  if isempty(rot), note{end+1} = 'orientation: not known';
  else,            note{end+1} = sprintf('orientation: turn %d degrees clockwise to make it upright (as recorded by the camera)', rot); end
  info = struct('decoder', 'libraw', 'camera', strtrim(cam{1}), 'cfa', cfa, 'bl', mean(blc), 'blc', blc, ...
                'wl', wl, 'mul', mul, 'M', M, 'rot', rot, 'shot', shot_info(f, txt), 'note', {note});
end

function a = read_pgm16(f)                          % a 16-bit PGM, read directly (three times as quick as imread)
  fid = fopen(f, 'r', 'ieee-be');
  if fid < 0, error('raw_read: cannot open %s', f); end
  unwind_protect
    hd = [];                                        % header: P5, width, height, largest value; '#' starts a comment
    while numel(hd) < 4
      ln = fgetl(fid);
      if ~ischar(ln), error('raw_read: %s: PGM header cut short', f); end
      ln = regexprep(ln, '#.*', '');
      if isempty(hd)
        if ~strncmp(ln, 'P5', 2), error('raw_read: %s is not a binary PGM', f); end
        hd = 5;  ln = ln(3:end);
      end
      hd = [hd, sscanf(ln, '%d')'];
    end
    if numel(hd) ~= 4 || hd(4) <= 255, error('raw_read: %s: expected a 16-bit PGM', f); end
    a = fread(fid, [hd(2) hd(3)], 'uint16=>uint16')';      % stored row by row, high byte first
    if ~isequal(size(a), [hd(3) hd(2)]), error('raw_read: %s: PGM data cut short', f); end
  unwind_protect_cleanup
    fclose(fid);
  end_unwind_protect
end

function sh = shot_info(f, txt)                     % lens and exposure, from the decoder's report and exiftool
  sh = struct('lens', {{}}, 'focal', [], 'aperture', [], 'distance', [], 'make', '', 'model', '', 'crop', []);
  if isempty(f), return; end
  num = @(pat) str2double(regexp(txt, pat, 'tokens', 'once'));
  v = num('\nFocal length:\s*([\d.]+)');  if ~isempty(v) && v > 0, sh.focal = v; end
  v = num('\nAperture:\s*f/([\d.]+)');     if ~isempty(v) && v > 0, sh.aperture = v; end
  t = regexp(txt, '\n\s*Lens:[ \t]*([^\n]*\S)', 'tokens');
  for k = 1:numel(t), sh.lens{end + 1} = strtrim(t{k}{1}); end
  t = regexp(txt, 'Normalized Make/Model: =([^/=]*)/([^=]*)=', 'tokens', 'once');
  if isempty(t), t = regexp(txt, 'Camera:\s*(\S+)\s+([^\n]*)', 'tokens', 'once'); end
  if ~isempty(t), sh.make = strtrim(t{1});  sh.model = strtrim(t{2}); end
  if have('exiftool')
    [st, ex] = system(sprintf(['exiftool -S -LensID -LensModel -FocusDistance# -Make -Model ' ...
                               '-ScaleFactor35efl# -FocalLength# -FNumber# %s 2>%s'], shq(f), nulldev()));
    if st == 0
      tag = @(n) regexp(ex, ['(?:^|\n)' n ': ([^\n]*)'], 'tokens', 'once');
      for n = {'LensID', 'LensModel'}
        t = tag(n{1});
        if ~isempty(t) && ~isempty(regexp(t{1}, '[A-Za-z]{2}.*\d', 'once')), sh.lens{end + 1} = strtrim(t{1}); end   % a name, not a code
      end
      t = tag('FocusDistance');     if ~isempty(t), v = str2double(t{1});  if v > 0, sh.distance = v; end, end
      t = tag('ScaleFactor35efl');  if ~isempty(t), v = str2double(t{1});  if v > 0, sh.crop = v; end, end
      t = tag('FocalLength');       if ~isempty(t) && isempty(sh.focal),    v = str2double(t{1});  if v > 0, sh.focal = v; end, end
      t = tag('FNumber');           if ~isempty(t) && isempty(sh.aperture), v = str2double(t{1});  if v > 0, sh.aperture = v; end, end
      t = tag('Model');             if ~isempty(t), sh.model = strtrim(t{1}); end      % as the camera writes it
      t = tag('Make');              if ~isempty(t), sh.make = strtrim(t{1}); end
    end
  end
  sh.lens = unique(sh.lens, 'stable');
end

function d = nulldev()
  if ispc(), d = 'nul'; else, d = '/dev/null'; end
end

function M = getmat(txt, head)                      % 3 rows of 3 numbers after a heading
  M = [];
  t = regexp(txt, [head '((?:[ \t]*-?[\d.]+[ \t]+-?[\d.]+[ \t]+-?[\d.]+[ \t]*\n){3})'], 'tokens', 'once');
  if isempty(t), return; end
  v = sscanf(t{1}, '%f');
  if numel(v) == 9, M = reshape(v, 3, 3)'; end
end

% ======================================================================
function [m, info] = read_dcraw(f)
  [st, txt] = system(sprintf('dcraw -i -v %s 2>&1', shq(f)));
  dcraw_check(st, txt, '-i -v', f);
  note = {};
  cam = regexp(txt, 'Camera:\s*([^\n]*)', 'tokens', 'once');  if isempty(cam), cam = {''}; end
  p = regexp(txt, 'Filter pattern:\s*([RGB/]+)', 'tokens', 'once');
  if isempty(p), error('raw_read: no Bayer filter pattern in %s (not a Bayer raw?)', f); end
  cfa = strrep(p{1}, '/', '');  cfa = cfa(1:min(4, end));
  mu  = regexp(txt, 'Camera multipliers:([^\n]*)', 'tokens', 'once');
  mul = []; if ~isempty(mu), mul = sscanf(mu{1}, '%f')'; end
  if numel(mul) < 3 || any(mul(1:3) <= 0), mul = []; else, mul = mul(1:3); end
  if isempty(mul), note{end+1} = 'white balance: none in the file';
  else,            note{end+1} = 'white balance: as shot (dcraw)'; end
  % full mosaic, and a half-size decode whose log gives black and white level; both at once
  [imgs, logs] = dcraw_tiff({'-D -4 -T -t 0', '-v -h -4 -T -t 0 -o 0 -r 1 1 1 1'}, f);
  m = imgs{1};
  d = regexp(logs{2}, 'darkness (\d+), saturation (\d+)', 'tokens', 'once');
  if isempty(d)
    bl = 0;  wl = 16383;
    warning(['raw_read: could not read black/white level from dcraw for %s; ' ...
             'assuming 0 and 16383. Pass ''bl'' and ''wl'' if that is wrong.'], f);
    note{end+1} = 'black 0, white 16383: assumed';
  else
    bl = str2double(d{1});  wl = str2double(d{2});
    note{end+1} = sprintf('black level %d, white level %d: dcraw', bl, wl);
  end
  note{end+1} = 'colour matrix: none (dcraw does not report it; pass ''M'' or install LibRaw''s tools)';
  note{end+1} = 'orientation: not known (dcraw does not report it; pass ''rotate'' or install LibRaw''s tools)';
  info = struct('decoder', 'dcraw', 'camera', strtrim(cam{1}), 'cfa', cfa, 'bl', bl, 'blc', [bl bl bl bl], ...
                'wl', wl, 'mul', mul, 'M', [], 'rot', [], 'shot', shot_info(f, txt), 'note', {note});
end

function [imgs, logs] = dcraw_tiff(jobs, f)        % run dcraw -c into temp TIFFs
% jobs: cell array of dcraw argument strings, run at the same time (one
% process each, so a multi-core machine decodes them in parallel). On
% Windows (cmd.exe has no background jobs) they run one after another.
  n = numel(jobs);  tmp = cell(n, 3);               % .tiff, .log, .status per job
  for k = 1:n, b = tempname(); tmp(k,:) = {[b '.tiff'], [b '.log'], [b '.st']}; end
  imgs = cell(1, n);  logs = cell(1, n);  stw = -ones(1, n);
  unwind_protect                                    % temp files go even on error
    if ispc()
      for k = 1:n
        stw(k) = system(sprintf('dcraw %s -c %s > %s 2> %s', jobs{k}, ...
                        shq(f), shq(tmp{k,1}), shq(tmp{k,2})));
      end
    else
      cmd = '';
      for k = 1:n
        cmd = [cmd sprintf('(dcraw %s -c %s > %s 2> %s; echo $? > %s) & ', jobs{k}, ...
               shq(f), shq(tmp{k,1}), shq(tmp{k,2}), shq(tmp{k,3}))];
      end
      system([cmd 'wait']);
    end
    for k = 1:n
      st = stw(k);  if exist(tmp{k,3}, 'file'), st = str2double(fileread(tmp{k,3})); end
      logs{k} = '';  if exist(tmp{k,2}, 'file'), logs{k} = fileread(tmp{k,2}); end
      dcraw_check(st, logs{k}, jobs{k}, f);
      fi = dir(tmp{k,1});
      if isempty(fi) || fi.bytes == 0
        error('raw_read: dcraw %s produced no image for %s%s', jobs{k}, f, msg_tail(logs{k}));
      end
      imgs{k} = imread(tmp{k,1});
    end
  unwind_protect_cleanup
    for p = tmp(:)', if exist(p{1}, 'file'), delete(p{1}); end, end
  end_unwind_protect
end

function dcraw_check(st, out, args, f)              % turn a dcraw exit status into an error
  if st == 127 || (ispc() && st == 9009)            % "command not found" in sh / cmd.exe
    error('raw_read: dcraw not found. Install it (e.g. apt install dcraw / brew install dcraw) or put it on the PATH.');
  elseif st ~= 0
    hint = '';
    if ~isempty(regexp(out, 'Unexpected end of file|Cannot decode', 'once'))
      hint = '  (dcraw dates from 2018 and does not know recent cameras: install LibRaw''s tools)';
    end
    error('raw_read: dcraw %s failed on %s (exit %d)%s%s', args, f, st, msg_tail(out), hint);
  end
end

% ======================================================================
function tf = have(cmd)                             % is a program on the PATH?
  if ispc(), [st, ~] = system(sprintf('where %s >nul 2>&1', cmd));
  else,      [st, ~] = system(sprintf('command -v %s >/dev/null 2>&1', cmd)); end
  tf = st == 0;
end

function t = msg_tail(s)                            % ': <message>' or nothing
  s = strtrim(s);  if isempty(s), t = ''; else, t = [': ' s]; end
end

function q = shq(s)                                 % quote a path for the system shell
  if ispc()
    q = ['"' s '"'];                                % cmd.exe; Windows paths cannot contain "
  else
    q = ['''' strrep(s, '''', '''\''''') ''''];     % POSIX sh
  end
end
