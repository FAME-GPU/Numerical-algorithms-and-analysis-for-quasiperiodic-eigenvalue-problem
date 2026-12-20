function file = example1_reference_file(name)
% Build missing Pruefer reference tables from the model and cell parameters.
root = fileparts(mfilename('fullpath'));
folder = fullfile(root,'computed','reference');
file = fullfile(folder,name);
switch name
    case {'reference_original.csv','reference_sequence.csv'}
        if ~isfile(file)
            run_example1('reference_initial');
        end
    case {'reference.csv','reference_summary.csv','reference_check_sequence.csv'}
        required = {'reference.csv','reference_summary.csv','reference_check_sequence.csv'};
        if ~all(cellfun(@(f)isfile(fullfile(folder,f)),required))
            run_example1('reference');
        end
    otherwise
        error('example1:UnknownReference','Unknown reference table %s.',name);
end
assert(isfile(file),'Reference generation did not produce %s.',file);
end
