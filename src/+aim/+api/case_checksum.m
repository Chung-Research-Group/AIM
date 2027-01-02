function digest = case_checksum(bytes)
%CASE_CHECKSUM SHA-256 of the input bytes or UTF-8 review record.
    if ischar(bytes)
        bytes = unicode2native(bytes,'UTF-8');
    end
    hash = java.security.MessageDigest.getInstance('SHA-256');
    hash.update(typecast(bytes,'int8'));
    digest = lower(reshape(dec2hex(typecast(hash.digest(),'uint8'),2).',1,[]));
end
