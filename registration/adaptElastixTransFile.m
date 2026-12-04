function adaptElastixTransFile(filenameIn, filenameOut, parsToAdapt, values)
%ADAPTELASTIXTRANSFILE Copy a transform with selected parameter replacements.
if ~iscell(parsToAdapt), parsToAdapt = {parsToAdapt}; end
if ~iscell(values), values = {values}; end
if numel(parsToAdapt) ~= numel(values)
    error('seeVR:TransformParameters','Provide a value for each transform parameter.');
end
contents = fileread(filenameIn);
for k = 1:numel(parsToAdapt)
    name = char(parsToAdapt{k});
    key = ['(?m)^\s*\(' regexptranslate('escape',name) '[ \t]+[^\r\n]*\)'];
    [first,last] = regexp(contents,key,'start','end','once');
    if isempty(first)
        error('seeVR:TransformParameterMissing','Parameter %s not found in %s.',name,filenameIn);
    end
    value = char(string(values{k}));
    if isempty(regexp(value,'^[+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?$','once'))
        value = ['"' value '"'];
    end
    contents = [contents(1:first-1) '(' name ' ' value ')' contents(last+1:end)];
end
fid = fopen(filenameOut,'w');
if fid < 0, error('seeVR:TransformWriteFailed','Cannot write %s.',filenameOut); end
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s',contents);
end
