function varargout = seeVRRecordAnalysis(tool, inputs, opts)
%SEEVRRECORDANALYSIS Run a supported stage in an isolated, replayable folder.
[roles, outputCount] = seeVRRecordedStage(tool);
base = opts;
if isfield(opts,'run_root') && ~isempty(opts.run_root), base.resultsdir = opts.run_root; end
base = seeVRResultDir(base);
runRoot = seeVRDirectory(fullfile(base.resultsdir,'runs',tool));
folder = seeVRUniqueDir(runRoot);
[~, runID] = fileparts(folder);
eventFile = fullfile(folder,'events.jsonl');
elapsed = tic;
event(eventFile, runID, tool, 'info', 'seeVR:RunStarted', 'Analysis started.', 0);

try
    % Preserve original inputs and invocation settings. These can be workspace arrays.
    snapshot = struct;
    inputEntries = struct;
    for k = 1:numel(roles)
        role = roles{k};
        [inputEntries.(role),retainSnapshot] = recordInput(opts,role,inputs{k});
        if retainSnapshot, snapshot.(role) = inputs{k}; end
    end
    invocation = opts;
    remove = intersect(fieldnames(invocation),{'run_record','run_design','record_capture', ...
        'run_root','resultsdir','figdir','plotdir','source_files','record_input_files'});
    invocation = rmfield(invocation,remove);
    invocation.record_run = false;

    if strcmp(tool,'lagCVR') && isfield(opts,'load_probe') && opts.load_probe
        source = fullfile(base.resultsdir,'final_probe.mat');
        if isfield(opts,'probe_file') && ~isempty(opts.probe_file), source = opts.probe_file; end
        if isfile(source)
            copyfile(source,fullfile(folder,'input_probe.mat'));
            invocation.probe_file = 'input_probe.mat';
            opts.probe_file = fullfile(folder,invocation.probe_file);
        else
            invocation.load_probe = false;
            opts.load_probe = false;
            event(eventFile,runID,tool,'warning','seeVR:ProbeNotFound', ...
                'Saved probe unavailable. The configured refinement path will be used.',toc(elapsed));
        end
    end

    snapshot.invocation_options = invocation;
    snapshotFile = fullfile(folder,'inputs.mat');
    save(snapshotFile,'-struct','snapshot','-v7.3');

    args = opts;
    args.resultsdir = folder;
    args.record_run = false;
    args.record_capture = true;
    args = rmfield(args,intersect(fieldnames(args),{'run_record','run_design','plotdir','qc_exports','record_input_files'}));
    result = cell(1,outputCount);
    [result{:}] = feval(tool,inputs{:},args);
    effective = result{end};
    if isfield(effective,'run_design')
        design = effective.run_design;
        save(fullfile(folder,'effective_design.mat'),'-struct','design','-v7.3');
        effective = rmfield(effective,'run_design');
    end

    if isfile(fullfile(folder,'input_probe.mat'))
        inputEntries.precomputed_probe = struct('kind','mat','path','input_probe.mat');
    end
    if isfield(effective,'qc_exports')
        names = fieldnames(effective.qc_exports);
        for k = 1:numel(names)
            qc = effective.qc_exports.(names{k});
            if qc.failed > 0
                event(eventFile,runID,tool,'warning','seeVR:QCExportFailed', ...
                    sprintf('%s failed to export %d requested files.',names{k},qc.failed),toc(elapsed));
            end
        end
    end
    if ismember(tool,{'fitTau','fitTau2'}) && effective.save_responses && ...
            ~isfile(fullfile(effective.dynamicdir,'tau_fits.nii.gz'))
        error('seeVR:IncompleteRun','The requested fitted response image was not saved.');
    end
    if isfield(effective,'cluster_gpu_fallback')
        event(eventFile,runID,tool,'warning','seeVR:ClusterGPUFallback', ...
            sprintf('Clustering used the CPU after GPU error %s.',effective.cluster_gpu_fallback),toc(elapsed));
    end
    [outputs,reports] = artifacts(folder);
    reports.events = 'events.jsonl';
    reports.invocation_options = 'inputs.mat';
    event(eventFile,runID,tool,'info','seeVR:RunOutputSaved','Analysis outputs saved.',toc(elapsed));

    sourceFile = which(tool);
    sourceHash = seeVRFileDigest(sourceFile);
    record = struct('schema','imaging-analysis-run','schema_version',1, ...
        'tool_id',tool,'tool_version',1,'producer','seeVR MATLAB','status','complete', ...
        'completed_utc',utcNow(),'inputs',inputEntries,'outputs',outputs,'reports',reports, ...
        'settings',settings(effective),'implementation',struct('matlab',version,'release',version('-release'), ...
        'tool_source_sha256',sourceHash,'platform',computer));
    temporary = [tempname(folder) '.json'];
    writeText(temporary,jsonencode(record,'PrettyPrint',true),'w');
    recordFile = fullfile(folder,'run.json');
    [ok,message] = movefile(temporary,recordFile);
    if ~ok, error('seeVR:RunPublishFailed','Could not publish "%s": %s',recordFile,message); end
catch problem
    severity = 'error';
    message = 'Analysis failed.';
    if strcmp(problem.identifier,'seeVR:SelectionCancelled')
        severity = 'info';
        message = 'Analysis cancelled.';
    end
    event(eventFile,runID,tool,severity,problem.identifier,message,toc(elapsed));
    rethrow(problem)
end
effective.record_run = true;
effective = rmfield(effective,'record_capture');
effective.run_root = base.resultsdir;
effective.run_record = recordFile;
result{end} = effective;
varargout = result;
end

function [entry,retainSnapshot] = recordInput(opts,role,value)
entry = struct('kind','matlab_variable','path','inputs.mat','variable',role);
retainSnapshot = true;
if ~isfield(opts,'record_input_files') || ~isfield(opts.record_input_files,role)
    return
end
path = char(java.io.File(char(opts.record_input_files.(role))).getCanonicalPath());
if ~isfile(path) || ~endsWith(path,{'.nii','.nii.gz'},'IgnoreCase',true)
    return
end
saved = niftiread(path);
if strcmp(class(saved),class(value)) && isequaln(saved,value)
    entry = struct('kind','nifti','path',path,'sha256',seeVRFileDigest(path));
    retainSnapshot = false;
end
end

function [outputs,reports] = artifacts(folder)
outputs = struct;
reports = struct;
files = dir(fullfile(folder,'**','*'));
files = files(~[files.isdir]);
for k = 1:numel(files)
    path = fullfile(files(k).folder,files(k).name);
    relative = strrep(path(numel(folder)+2:end),filesep,'/');
    [~,~,ext] = fileparts(relative);
    switch relative
        case {'events.jsonl','inputs.mat','input_probe.mat'}
            continue
        case 'effective_design.mat'
            reports.effective_design = relative;
            continue
    end
    [parent,stem,~] = fileparts(relative);
    [~,group] = fileparts(parent);
    key = matlab.lang.makeValidName([group '_' stem '_' erase(ext,'.')]);
    if startsWith(relative,'plotting/') || endsWith(relative,'.log')
        key = matlab.lang.makeUniqueStrings(key,fieldnames(reports),namelengthmax);
        reports.(key) = relative;
    else
        key = matlab.lang.makeUniqueStrings(key,fieldnames(outputs),namelengthmax);
        kind = erase(ext,'.');
        if endsWith(relative,{'.nii','.nii.gz'}), kind = 'nifti'; end
        outputs.(key) = struct('kind',kind,'path',relative);
    end
end
end

function result = settings(opts)
result = struct;
omit = {'info','headers','originalScaling','source_files','record_capture', ...
    'record_run','run_root','run_record','probe_file','elastixdir','seqpath'};
names = fieldnames(opts);
for k = 1:numel(names)
    field = names{k};
    if endsWith(lower(field),{'dir','path','file'}) || ismember(field,omit)
        continue
    end
    value = opts.(field);
    if (isnumeric(value) || islogical(value) || ischar(value) || isstring(value) || ...
            isstruct(value) || iscellstr(value)) && numel(value) <= 10000
        try
            jsonencode(value);
            result.(field) = value;
        catch
            % Full, typed invocation settings are available in the MAT input.
        end
    end
end
end

function event(path,id,tool,level,identifier,message,elapsed)
entry = struct('run_id',id,'stage',tool,'severity',level,'utc',utcNow(), ...
    'identifier',identifier,'message',message,'elapsed_seconds',elapsed);
writeText(path,jsonencode(entry),'a');
end

function writeText(path,stringValue,mode)
fid = fopen(path,mode,'n','UTF-8');
if fid < 0, error('seeVR:RunLogWriteFailed','Cannot write "%s".',path); end
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
if fprintf(fid,'%s\n',stringValue) < 0
    error('seeVR:RunLogWriteFailed','Cannot write "%s".',path);
end
end

function timestamp = utcNow
timestamp = char(datetime('now','TimeZone','UTC','Format',"yyyy-MM-dd'T'HH:mm:ss.SSS'Z'"));
end
