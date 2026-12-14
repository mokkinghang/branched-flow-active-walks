# ==============================================================================
# I/O helpers for JSON and JLD2 files, shared by all scripts
#
# save_data_to_json / read_data_from_json: run parameters and arguments (JSON).
# save_data_to_jld2 / read_data_from_jld2: one array stored under the key "data"
#   (read_data_from_jld2 accepts another key).
# save_dict_to_jld2: one JLD2 file with several named arrays.
# get_file_extension / get_filename_wo_extension: file-name helpers.
# Included by the simulation, HPC and analysis scripts; not run on its own.
#
# Part of the branched-flow active-walks research code. Model, numerics and known
# limitations: docs/mathematical_model.md, docs/numerical_methods.md, docs/research_notes.md.
# ==============================================================================

using JLD2, FileIO, JSON

function save_data_to_json(data,filename)
    data_str = JSON.json(data)
    open(filename,"w") do f
        write(f,data_str)
    end
end

function read_data_from_json(filename)
    data = JSON.parsefile(filename)
    return data
end

function save_data_to_jld2(data,filename)
    save(filename, Dict("data" => data))
end

function read_data_from_jld2(filename;key="data")
	data = load(filename, key)
	return data    
end

function save_dict_to_jld2(dict,filename)
    save(filename, dict)
end

function get_file_extension(filename)
    try
        dot_idx = findlast(isequal('.'),filename)
    catch
        return 0
    end
    return filename[dot_idx:end]
end

function get_filename_wo_extension(filename)
    dot_idx = findlast(isequal('.'),filename)
    return filename[1:dot_idx-1]
end