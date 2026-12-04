function [times, controlTimes, events, parser] = seeVRReadGasEvents(filename)
%SEEVRREADGASEVENTS Read the two supported tab-delimited event layouts.
fid = fopen(filename,'r');
if fid < 0, error('seeVR:EventImportFailed','Could not open "%s".',filename); end
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
header = fgetl(fid);
if ~ischar(header), error('seeVR:EventImportFailed','Event file is empty: %s.',filename); end
try
    switch count(header,char(9))
        case 2
            [times,controlTimes,events] = import_Events(filename);
            parser = 'v1';
        case 3
            [times,~,controlTimes,events] = import_Events_V2(filename);
            parser = 'v2';
        otherwise
            error('seeVR:EventColumns','Expected three or four tab-delimited columns.');
    end
    validateattributes(times,{'numeric'},{'vector','real','finite','nonempty'});
    if numel(events) ~= numel(times) || any(diff(times) < 0)
        error('seeVR:EventTimes','Events and timestamps must correspond in acquisition order.');
    end
catch
    error('seeVR:EventImportFailed','Could not read event file "%s".',filename);
end
end
