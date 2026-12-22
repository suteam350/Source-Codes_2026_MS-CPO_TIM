function Bm = load_measurement(label)
%LOAD_MEASUREMENT  Load one measured 75-channel snapshot and average it.
%
%   Bm = load_measurement(label) returns a 25x3 matrix in tesla.
%     label : configuration label, e.g. '100114'
%
%   File format (data/measurements/data_once_<label>.txt):
%     col 1      : timestamp (not used)
%     cols 2..76 : 75 field components in microtesla, interleaved per sensor
%                  [s1_Bx s1_By s1_Bz s2_Bx ... s25_Bz]
%     Each channel is sampled 300 times.
%
%   Averaging follows the protocol used for the paper: the rows are grouped
%   into batches of 50; if the number of rows is not a multiple of 50 the tail
%   is zero-padded, and the channel means over all batches are averaged.

P = mscpo_paths();
fn = fullfile(P.data, 'measurements', sprintf('data_once_%s.txt', label));
if ~isfile(fn)
    error('load_measurement:fileNotFound', 'Measurement file not found: %s', fn);
end

raw = load(fn);
if size(raw, 2) < 76
    error('load_measurement:badFormat', 'Expected at least 76 columns in %s', fn);
end
sensor_data = raw(:, 2:76);

batch_size = 50;
pad_len = mod(size(sensor_data, 1), batch_size);
if pad_len ~= 0
    sensor_data = [sensor_data; zeros(batch_size - pad_len, 75)]; %#ok<AGROW>
end
reshaped = reshape(sensor_data', 75, batch_size, []);
total_mean = mean(mean(reshaped, 2), 3)';

Bm = reshape(total_mean, 3, 25)' * 1e-6;   % microtesla -> tesla, 25x3
end
