function [mapKeys, mapVals] = load_soz_category_map(xlsxPath, validCats)
%LOAD_SOZ_CATEGORY_MAP  Read the contact-to-SOZ-category table.
%
%   [mapKeys, mapVals] = load_soz_category_map(xlsxPath, validCats)
%
%   The table (cfg.files.soz_category_map) has one row per SOZ contact with
%   columns Subject, ChannelName and SOZCategory; categories come from the
%   contact-by-contact AAL3 assignment (Methods 2.1). Rows whose category is
%   not in validCats are ignored.
%
%   mapKeys : "SUB<3-digit id>::<CHANNEL NAME>" (upper case)
%   mapVals : category of each key
%   Use soz_subject_key(subject) + "::" + upper(channel) to look up a contact.

assert(isfile(xlsxPath), 'SOZ category map not found: %s', xlsxPath);
T  = readtable(xlsxPath, 'VariableNamingRule', 'preserve');
vn = string(T.Properties.VariableNames);
ci_subj = find(strcmpi(vn, 'Subject'), 1);
ci_chan = find(strcmpi(vn, 'ChannelName'), 1);
ci_cat  = find(strcmpi(vn, 'SOZCategory'), 1);
assert(~isempty(ci_subj) && ~isempty(ci_chan) && ~isempty(ci_cat), ...
    'The category table needs columns Subject, ChannelName, SOZCategory.');

subjCol = string(T{:, ci_subj});
chanCol = string(T{:, ci_chan});
catCol  = strip(string(T{:, ci_cat}));
keep    = ismember(catCol, string(validCats));
subjCol = subjCol(keep); chanCol = chanCol(keep); catCol = catCol(keep);

mapKeys = arrayfun(@soz_subject_key, subjCol) + "::" + upper(strip(chanCol));
mapVals = catCol;
[u, ~, ic] = unique(mapKeys);
assert(numel(u) == numel(mapKeys), ...
    'Duplicate Subject/ChannelName rows in the category table (e.g. %s).', ...
    char(u(find(accumarray(ic, 1) > 1, 1))));
end
