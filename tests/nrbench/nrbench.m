function R = nrbench(file, nr, iso_gain, demosaic)
% NRBENCH  Score noise reduction against a known answer.
%
%   nrbench('../../samples/PB200163.ORF')                    % default 'nr', four noise levels
%   nrbench(file, {[0 0], [1 1], [1 0.5]}, [0.25 1 4])       % compare settings
%   R = nrbench(file, {[1 1]}, 1, 'half');
%
% A real frame is reduced to quarter size by averaging 4 x 4 pixels of the same
% colour, which leaves it nearly free of noise. Noise as a sensor makes it
% (variance = a * level + b; a and b as measured on a Nikon D610 at ISO 3200,
% times iso_gain) is added, the noisy frame is developed with each 'nr' setting
% and compared with the clean frame developed without noise reduction.
%
% Prints and returns PSNR in dB (higher is better) for the whole image, for
% brightness and for colour: R(setting, [all brightness colour], noise level).
% iso_gain 1 is the D610 at ISO 3200; 0.25 about ISO 800; 4 about ISO 12800.
%
% Mind what this measures: the reduced frame is far sharper per pixel than a
% real one, so it punishes smoothing harder than real pictures do.

  if nargin < 2 || isempty(nr), nr = {[0 0], [1 1]}; end
  if nargin < 3 || isempty(iso_gain), iso_gain = [0.06 0.25 1 4]; end
  if nargin < 4, demosaic = 'edge'; end
  addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..'));
  A_NOISE = 4.64e-4;  B_NOISE = 1.41e-6;            % D610, ISO 3200 (raw_noise on a real frame)
  ws = warning();  warning('off', 'all');  od = pwd;  tmp = tempname();  mkdir(tmp);
  file = make_absolute_filename(file);
  unwind_protect
    cd(tmp);
    [m, I] = raw_read(file);  m = single(m(1:2*floor(end/2), 1:2*floor(end/2)));
    x = (m - I.bl) / (I.wl - I.bl);
    h = 8 * floor(rows(x) / 8);  w = 8 * floor(columns(x) / 8);  x = x(1:h, 1:w);  c = zeros(h / 4, w / 4, 'single');
    for i = 1:2, for j = 1:2                         % average 4 x 4 pixels of each colour
      P = x(i:2:end, j:2:end);  P = reshape(P, 4, rows(P) / 4, 4, columns(P) / 4);
      c(i:2:end, j:2:end) = squeeze(mean(mean(P, 1), 3));
    end, end
    O = {'cfa', I.cfa, 'bl', 2000, 'wl', 62000, 'wb', [1 1 1], 'hot', 0, 'demosaic', demosaic};
    if ~isempty(I.M),   O = [O, {'M', I.M}]; end
    if ~isempty(I.mul), O{8} = I.mul(1:3) / I.mul(2); end
    imwrite(uint16(round(c * 60000 + 2000)), 'clean.tif');
    [ref, J] = raw_develop('clean.tif', O{:}, 'nr', 0);
    E = {'expose', 'sensor', 'ev', -log2(J.scale)};  % the same exposure for every version
    R = zeros(numel(nr), 3, numel(iso_gain));
    for g = 1:numel(iso_gain)
      randn('state', 12);
      nz = c + sqrt(iso_gain(g) * (A_NOISE * max(c, 0) + B_NOISE)) .* randn(size(c));
      imwrite(uint16(round(nz * 60000 + 2000)), 'noisy.tif');
      printf('noise x %g (about ISO %d on a D610)\n', iso_gain(g), round(3200 * iso_gain(g)));
      for q = 1:numel(nr)
        o = raw_develop('noisy.tif', O{:}, E{:}, 'nr', nr{q});
        d = double(o) - double(ref);  ps = @(e) 10 * log10(255 ^ 2 / mean(e(:) .^ 2));
        dy = 0.299 * d(:,:,1) + 0.587 * d(:,:,2) + 0.114 * d(:,:,3);
        R(q, :, g) = [ps(d), ps(dy), ps(cat(3, 0.713 * (d(:,:,1) - dy), 0.564 * (d(:,:,3) - dy)))];
        printf('  nr %-10s  all %.2f   brightness %.2f   colour %.2f dB\n', mat2str(nr{q}), R(q, :, g));
      end
    end
  unwind_protect_cleanup
    cd(od);  confirm_recursive_rmdir(false, 'local');  rmdir(tmp, 's');  warning(ws);
  end_unwind_protect
end
