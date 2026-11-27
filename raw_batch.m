function R = raw_batch(src, outdir, varargin)
% RAW_BATCH  Develop many raw files with the same options.
%
%   raw_batch('shots')                                   % every raw file in the folder -> shots/developed/*.jpg
%   raw_batch('shots/*.NEF', 'out', 'lut', 'film.cube')  % by wildcard, into the folder out
%   raw_batch({'a.NEF', 'b.ORF'}, 'out', 'format', 'tif', 'bits', 16)
%   R = raw_batch('shots', '', 'overwrite', false);      % only what is not there yet
%
% src    : a folder (all files with a raw extension in it, not in subfolders),
%          a wildcard, or a cell array of file names
% outdir : where the results go; made if missing. '' or left out: the folder
%          "developed" beside the first source file. Each result is named after
%          its raw file. Two sources with the same name (a.NEF and a.ORF) would
%          land on the same file: the later ones get their extension added
%          (a.jpg, a_ORF.jpg).
%
% Options of raw_batch itself:
%   'format'     'jpg' (default) | 'png' | 'tif'. With 'bits', 16 the default
%                is 'tif'.
%   'overwrite'  true (default) | false: skip files whose result exists already
% Every other option goes to raw_develop unchanged ('lut', 'ev', 'wb', 'nr',
% 'demosaic', 'bits', ...: see  help raw_develop), and applies to every file.
%
% A file that fails does not stop the run: its error is printed and recorded,
% and the next file is developed.
%
% R : one entry per file: file, saved ('' if failed or skipped), status ('ok',
%     'skipped' or 'failed'), error (message, '' if none), time (seconds)

  if nargin < 2, outdir = ''; end
  if ~ischar(outdir), error('raw_batch: the second argument is the output folder'); end
  fmt = '';  over = true;  pass = {};  bits = 8;
  if mod(numel(varargin), 2), error('raw_batch: options must be name, value pairs'); end
  for i = 1:2:numel(varargin)
    switch lower(varargin{i})
      case 'format',    fmt = lower(strrep(varargin{i + 1}, '.', ''));
      case 'overwrite', over = logical(varargin{i + 1});
      case 'save',      error('raw_batch: ''save'' names one file; give the output folder and ''format'' instead');
      otherwise
        if strcmpi(varargin{i}, 'bits'), bits = varargin{i + 1}; end
        pass(end + 1:end + 2) = varargin(i:i + 1);
    end
  end
  if isempty(fmt), if isequal(bits, 16), fmt = 'tif'; else, fmt = 'jpg'; end, end
  if ~any(strcmp(fmt, {'jpg', 'png', 'tif'})), error('raw_batch: ''format'' must be ''jpg'', ''png'' or ''tif'''); end

  files = list_files(src);
  if isempty(files), error('raw_batch: no raw files found for %s', disp_src(src)); end
  if isempty(outdir), outdir = fullfile(fileparts(make_absolute_filename(files{1})), 'developed'); end
  outdir = tilde_expand(outdir);
  if ~exist(outdir, 'dir'), [ok, msg] = mkdir(outdir);  if ~ok, error('raw_batch: cannot make %s: %s', outdir, msg); end, end

  n = numel(files);  used = {};
  R = struct('file', files(:), 'saved', '', 'status', '', 'error', '', 'time', 0);
  t0 = tic;
  for k = 1:n
    [~, base, ext] = fileparts(files{k});
    if any(strcmpi(used, base)), base = [base '_' strrep(ext, '.', '')]; end   % a.NEF and a.ORF
    used{end + 1} = base;
    out = fullfile(outdir, [base '.' fmt]);
    fprintf('%*d/%d  %s', numel(num2str(n)), k, n, files{k});
    if ~over && exist(out, 'file')
      R(k).status = 'skipped';  R(k).saved = out;  fprintf('  -> there already, skipped\n');  continue;
    end
    t = tic;
    try
      [~, I] = raw_develop(files{k}, pass{:}, 'save', out);
      R(k).status = 'ok';  R(k).saved = I.saved;  R(k).time = toc(t);
      fprintf('  -> %s  (%d x %d, %.0f s)\n', out, I.size(2), I.size(1), R(k).time);
    catch e
      if ~isempty(regexp(e.message, '^raw_develop: (unknown option|options must|LUT not found|a JPEG holds|''\w+'' must)', 'once'))
        fprintf('\n');  rethrow(e);                   % a wrong option is wrong for every file: stop here
      end
      R(k).status = 'failed';  R(k).error = e.message;  R(k).time = toc(t);
      fprintf('  FAILED: %s\n', e.message);
    end
  end
  st = {R.status};
  fprintf('%d developed, %d skipped, %d failed, in %.0f s. Results in %s\n', nnz(strcmp(st, 'ok')), ...
          nnz(strcmp(st, 'skipped')), nnz(strcmp(st, 'failed')), toc(t0), outdir);
  if nargout == 0, clear R; end
end

% ======================================================================
function files = list_files(src)
  RAWEXT = {'.nef', '.nrw', '.orf', '.ori', '.cr2', '.cr3', '.crw', '.arw', '.srf', '.sr2', '.raf', '.rw2', ...
            '.dng', '.pef', '.srw', '.erf', '.kdc', '.dcr', '.mrw', '.3fr', '.iiq', '.x3f', '.rwl', '.raw'};
  if iscellstr(src)
    files = cellfun(@tilde_expand, src(:)', 'UniformOutput', false);  return;   % as given; a missing one fails on its turn
  end
  if ~ischar(src), error('raw_batch: give a folder, a wildcard or a cell array of file names'); end
  src = tilde_expand(src);
  if exist(src, 'dir')
    d = dir(src);  d = d(~[d.isdir]);  keep = false(size(d));
    for i = 1:numel(d), [~, ~, e] = fileparts(d(i).name);  keep(i) = any(strcmpi(e, RAWEXT)); end
    files = sort(cellfun(@(nm) fullfile(src, nm), {d(keep).name}, 'UniformOutput', false));
  else
    files = sort(glob(src))';                       % a wildcard, or one file
  end
end

function s = disp_src(src)
  if ischar(src), s = src; else, s = sprintf('a list of %d names', numel(src)); end
end
