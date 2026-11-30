function ivim_exp_vaf_ballistic_check_xps(xps)
% Check XPS fields required by the near-ballistic IVIM exponential-VAF model.

mdm_xps_check(xps);

required_fields = { ...
    'n', ...
    'b', ...
    'alpha2', ...
    'K1', ...
    's_ind'};

for i = 1:numel(required_fields)
    if ~isfield(xps, required_fields{i})
        error('ivim_exp_vaf_ballistic_check_xps:MissingXpsField', ...
            'xps.%s required.', required_fields{i});
    end
end

vector_fields = {'b', 'alpha2', 'K1', 's_ind'};

for i = 1:numel(vector_fields)
    field_name = vector_fields{i};

    if numel(xps.(field_name)) ~= xps.n
        error('ivim_exp_vaf_ballistic_check_xps:InvalidFieldLength', ...
            'xps.%s must have xps.n elements.', field_name);
    end
end

if any(xps.s_ind(:) < 1) || any(xps.s_ind(:) ~= round(xps.s_ind(:)))
    error('ivim_exp_vaf_ballistic_check_xps:InvalidSInd', ...
        'xps.s_ind must contain positive integer group indices.');
end

if ~isequal(unique(xps.s_ind(:))', 1:max(xps.s_ind(:)))
    error('ivim_exp_vaf_ballistic_check_xps:MissingSeries', ...
        's_ind must contain consecutive series indices starting at 1.');
end
end
