function frf = load_acoustic_frf(filePath)
%LOAD_ACOUSTIC_FRF Load the processed three-axis acoustic transfer function.

arguments
    filePath (1,:) char {mustBeFile}
end

loaded = load(filePath);
if ~isfield(loaded, 'Processed_FRF_Data')
    error('AVOID:AcousticFrf', 'Expected Processed_FRF_Data in "%s".', filePath);
end
source = loaded.Processed_FRF_Data;
axisNames = {'x', 'y', 'z'};
frf = struct('frequency_hz', [], 'amplitude', struct(), 'source_file', filePath);
for index = 1:numel(axisNames)
    axisName = axisNames{index};
    sourceField = sprintf('T1_%s_Axis', upper(axisName));
    if ~isfield(source, sourceField)
        error('AVOID:AcousticFrf', 'Missing field "%s" in Processed_FRF_Data.', sourceField);
    end
    record = source.(sourceField);
    if ~isfield(record, 'Normalized_Amplitude') || ~isfield(record, 'Frequency_Hz')
        error('AVOID:AcousticFrf', 'FRF record "%s" has unexpected fields.', sourceField);
    end
    if isempty(frf.frequency_hz)
        frf.frequency_hz = record.Frequency_Hz(:);
    end
    frf.amplitude.(axisName) = record.Normalized_Amplitude(:);
end
end
