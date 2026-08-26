function frf = load_vibration_frf(folderPath)
%LOAD_VIBRATION_FRF Load the nine processed head-coil vibration FRFs.
%   Field frf.amplitude.<inputAxis>.<outputAxis> holds the supplied vector.

arguments
    folderPath (1,:) char {mustBeFolder}
end

inputAxes = {'x', 'y', 'z'};
outputAxes = {'u', 'v', 'w'};
legacyOutputAxes = {'x', 'y', 'z'};
frf = struct('amplitude', struct(), 'source_directory', folderPath);
for inputIndex = 1:numel(inputAxes)
    for outputIndex = 1:numel(outputAxes)
        inputAxis = inputAxes{inputIndex};
        legacyOutput = legacyOutputAxes{outputIndex};
        candidates = { ...
            sprintf('frf_vibration_head_%s_to_%s_10_500hz.mat', inputAxis, legacyOutput), ...
            sprintf('FRF_%s_%s_10_500_headonly.mat', upper(inputAxis), legacyOutput)};
        filePath = '';
        for candidateIndex = 1:numel(candidates)
            candidatePath = fullfile(folderPath, candidates{candidateIndex});
            if isfile(candidatePath)
                filePath = candidatePath;
                break;
            end
        end
        if isempty(filePath)
            error('AVOID:VibrationFrf', 'Cannot find the FRF for %s-to-%s in "%s".', inputAxis, outputAxes{outputIndex}, folderPath);
        end
        loaded = load(filePath);
        names = fieldnames(loaded);
        if numel(names) ~= 1 || ~isnumeric(loaded.(names{1}))
            error('AVOID:VibrationFrf', 'Expected one numeric vector in "%s".', filePath);
        end
        frf.amplitude.(inputAxis).(outputAxes{outputIndex}) = loaded.(names{1})(:);
    end
end
end
