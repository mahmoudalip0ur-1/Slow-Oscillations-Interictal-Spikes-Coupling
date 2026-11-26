function s = soz_subject_key(raw)
%SOZ_SUBJECT_KEY  Normalise a subject identifier to "SUB<3-digit id>".
s = upper(strip(string(raw)));
d = regexp(s, '\d+', 'match', 'once');
if strlength(d) > 0
    s = "SUB" + string(sprintf('%03d', str2double(d)));
end
end
