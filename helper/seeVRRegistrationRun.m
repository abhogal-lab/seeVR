function output = seeVRRegistrationRun(opts, program, folder, args, expected)
%SEEVRREGISTRATIONRUN Execute registration with argument boundaries and checked outputs.
folder = seeVRDirectory(folder);
if ispc
    binary = fullfile(opts.elastixdir,'windows',[program '.exe']);
elseif ismac
    binary = fullfile(opts.elastixdir,'mac','bin',program);
else
    binary = fullfile(opts.elastixdir,'linux','bin',program);
end
if ~isfile(binary)
    if ispc
        error('seeVR:MissingRegistrationExecutable','Executable not found: %s',binary);
    end
    binary = program;
end
parameters = 0;
for k = 1:numel(args)-1
    if ismember(args{k},{'-f','-m','-fMask','-mMask','-p','-in','-tp'})
        path = char(java.io.File(char(args{k+1})).getCanonicalPath());
        if ~isfile(path)
            error('seeVR:MissingRegistrationInput','Missing input for %s: %s',args{k},path);
        end
        if strcmp(args{k},'-p')
            parameters = parameters + 1;
            [~,stem,ext] = fileparts(path);
            stored = fullfile(folder,sprintf('parameter_%d_%s%s',parameters,stem,ext));
            [ok,message] = copyfile(path,stored);
            if ~ok, error('seeVR:RegistrationParameterCopy','Cannot copy %s: %s',path,message); end
            path = stored;
        end
        args{k+1} = path;
    end
end
output = cellfun(@(name) fullfile(folder,name),expected,'UniformOutput',false);
if any(cellfun(@isfile,output))
    error('seeVR:RegistrationOutputExists','Temporary registration folder is not fresh: %s',folder);
end
logFile = fullfile(folder,'process.log');
command = java.util.ArrayList;
command.add(char(binary));
for argument = [args {'-out',folder}]
    command.add(char(argument{1}));
end
builder = java.lang.ProcessBuilder(command);
builder.redirectErrorStream(true);
builder.redirectOutput(java.io.File(logFile));
builder.directory(java.io.File(folder));
if ~ispc && isfile(binary)
    environment = builder.environment();
    library = fullfile(fileparts(fileparts(binary)),'lib');
    if isfolder(library)
        if ismac, variable = 'DYLD_LIBRARY_PATH'; else, variable = 'LD_LIBRARY_PATH'; end
        inherited = getenv(variable);
        if ~isempty(inherited), library = [library pathsep inherited]; end
        environment.put(variable,library);
    end
end
try
    process = builder.start();
    cleanup = onCleanup(@() process.destroy()); %#ok<NASGU>
    status = process.waitFor();
catch
    error('seeVR:RegistrationProcessFailed','Could not run %s. See %s.',program,logFile);
end
if status ~= 0
    error('seeVR:RegistrationProcessFailed','%s exited with status %d. See %s.',program,status,logFile);
end
for k = 1:numel(output)
    if ~isfile(output{k})
        error('seeVR:MissingRegistrationOutput','%s did not generate %s. See %s.',program,expected{k},logFile);
    end
end
end
