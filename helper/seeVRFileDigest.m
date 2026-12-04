function value = seeVRFileDigest(path)
%SEEVRFILEDIGEST Calculate a SHA-256 digest without loading the complete file.
fid = fopen(path,'rb');
if fid < 0, error('seeVR:RunInputReadFailed','Cannot read "%s".',path); end
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
digest = java.security.MessageDigest.getInstance('SHA-256');
while ~feof(fid)
    bytes = fread(fid,1024*1024,'*uint8');
    if ~isempty(bytes), digest.update(bytes); end
end
value = lower(reshape(dec2hex(typecast(digest.digest(),'uint8'),2).',1,[]));
end
