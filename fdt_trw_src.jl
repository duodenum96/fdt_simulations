# Helper f'ns for FDT-TRW correspondence simulations

using Pkg
Pkg.activate(".")
using DifferentialEquations, GLMakie, StatsBase, Colors, FixedPointNumbers, Distributions,
    Interpolations, Random

colors = [RGBf(([234, 118, 203] ./ 255)...),
    RGBf(([221, 120, 120] ./ 255)...),
    RGBf(([136, 57, 239] ./ 255)...),
    RGBf(([210, 15, 57] ./ 255)...),
    RGBf(([230, 69, 83] ./ 255)...),
    RGBf(([254, 100, 11] ./ 255)...),
    RGBf(([223, 142, 29] ./ 255)...),
    RGBf(([64, 160, 43] ./ 255)...)]

inch = 96
pt = 4 / 3
cm = inch / 2.54
fontsize = 12pt

end_time = 50.0

dt = 0.01
times = (-10*dt):dt:end_time

function langevin(du, u, p, t)
    du[1] = -(1 / p[1]) * u[1] + p[3](t)
    return nothing
end

function langevin_no_input(du, u, p, t)
    du[1] = -(1 / p[1]) * u[1]
    return nothing
end


function langevin_noise(du, u, p, t)
    du[1] = p[2]
    return nothing
end

input_amplitude = 3.0

function create_input(shape_1, shape_2, times, amplitude=input_amplitude)
    raw = pdf.(Gamma(shape_1), times) .- 0.35 * pdf.(Gamma(shape_2), times)
    return (raw ./ maximum(raw)) .* amplitude
end

function create_input(shape_1, shape_2, scale_1, scale_2, times, amplitude=input_amplitude)
    raw = pdf.(Gamma(shape_1, scale_1), times) .- 0.35 * pdf.(Gamma(shape_2, scale_2), times)
    return (raw ./ maximum(raw)) .* amplitude
end


function create_input(shapes::AbstractVector, times, amplitude=input_amplitude)
    return create_input(shapes[1], shapes[2], times, amplitude)
end

function plot_input(shape_1, shape_2, times, amplitude=1.0)
    fig = Figure()
    ax = Axis(fig[1, 1])
    p = lines!(ax, times, create_input(shape_1, shape_2, times, amplitude))
    return fig, ax, p
end

function plot_input(shape_1, shape_2, scale_1, scale_2, times, amplitude=input_amplitude)
    fig = Figure()
    ax = Axis(fig[1, 1])
    p = lines!(ax, times, create_input(shape_1, shape_2, scale_1, scale_2, times, amplitude))
    return fig, ax, p
end

function plot_gamma(shape, scale, times)
    f, ax, p = lines(times, pdf.(Gamma(shape, scale), times))
    return f, ax, p
end

function random_input(shape_1, shape_2, scale_1, scale_2, times, randomness_level_shape, randomness_level_scale)
    random_shape_1 = max(1.01, shape_1 + randn() * randomness_level_shape)
    random_shape_2 = max(1.01, shape_2 + randn() * randomness_level_shape)
    random_scale_1 = max(0.01, scale_1 + randn() * randomness_level_scale)
    random_scale_2 = max(0.01, scale_2 + randn() * randomness_level_scale)
    return create_input(random_shape_1, random_shape_2, random_scale_1, random_scale_2, times)
end

get_time(beginning, finish, times) = (times .> beginning) .& (times .<= finish)
get_nth_interval(n, interval, times) = get_time(n * interval, (n + 1) * interval, times)
get_nth_interval_with_padding(n, interval, times, pad) = get_time(n * interval, (n + 1) * interval + pad, times)
get_nth_interval(n, interval=interval) = get_nth_interval(n, interval, times)

function fill_inputs(interval, times, inputs)
    n_input = length(inputs)
    time_intervals = [get_nth_interval(i, interval, times) for i in 0:(n_input-1)]
    input_t_s = zeros(size(times))
    for i in 1:n_input
        input_t_s[time_intervals[i]] = inputs[i][time_intervals[1]]
    end
    return input_t_s
end

function unscramble(scramble_idx, t_s, times, n_input, interval=interval)
    # test code:
    # unscrambled_t_s = unscramble(scramble_idx, Array(scrambled_t_s.itp), times, n_input, interval)
    # lines(times, unscrambled_t_s)
    # lines!(times, input_t_s)

    inv_idx = invperm(scramble_idx)
    time_intervals = [get_nth_interval(i, interval, times) for i in 0:(n_input-1)]
    vector_t_s = [t_s[i] for i in time_intervals]
    unscrambled_t_s = zeros(size(t_s))
    for i in 1:n_input
        unscrambled_t_s[time_intervals[i]] = vector_t_s[inv_idx[i]]
    end
    return unscrambled_t_s
end


function get_scrambled_input_t_s(inputs, interval, words::Vector, times, n_words=length(words))
    scramble_idx = randperm(n_words)
    scrambled_input_t_s = fill_inputs(interval, times, inputs[scramble_idx])
    scrambled_t_s = cubic_spline_interpolation(times, scrambled_input_t_s)
    return scrambled_t_s, scramble_idx
end

function get_scrambled_input_t_s(inputs, interval, n_words::Int, times)
    scramble_idx = randperm(n_words)
    scrambled_input_t_s = fill_inputs(interval, times, inputs[scramble_idx])
    scrambled_t_s = cubic_spline_interpolation(times, scrambled_input_t_s)
    return scrambled_t_s, scramble_idx
end

# function _put_words_to_sentences(inputs, interval, n_words, n_words_per_sentence)
#     n_sentences = n_words ÷ n_words_per_sentence
#     idxs = [((i-1)*n_words_per_sentence+1):(i*n_words_per_sentence) for i in 1:n_sentences]
#     inputs_in_sentences = [inputs[idx] for idx in idxs]
#     return inputs_in_sentences, n_sentences
# end


function _put_words_to_sentences(inputs, interval, n_words, n_words_per_sentence)
    n_sentences = n_words ÷ n_words_per_sentence
    idxs = [(i*n_words_per_sentence+1):(i*n_words_per_sentence+n_words_per_sentence) for i in 0:(n_sentences-1)]
    inputs_in_sentences = [inputs[idx] for idx in idxs]
    return inputs_in_sentences, n_sentences
end

function get_scrambled_input_t_s_sentences(inputs, interval, n_words, n_words_per_sentence, times)
    inputs_in_sentences, n_sentences = _put_words_to_sentences(
        inputs, interval, n_words, n_words_per_sentence
    )
    scramble_idx = randperm(n_sentences)
    scrambled_sentences = inputs_in_sentences[scramble_idx]
    new_inputs = vcat(scrambled_sentences...)
    scrambled_t_s = cubic_spline_interpolation(times, fill_inputs(interval, times, new_inputs))
    return scrambled_t_s, scramble_idx
end

function unscramble_sentences(
        scramble_idx, t_s, times, n_words,
        n_words_per_sentence, interval=interval
    )
    n_sentences = n_words ÷ n_words_per_sentence
    inv_idx = invperm(scramble_idx)
    time_intervals = [get_nth_interval(i, interval, times) for i in 0:(n_words-1)]
    vector_t_s = [t_s[i] for i in time_intervals]
    sentences, n_sentences = _put_words_to_sentences(
        vector_t_s, interval, n_words, n_words_per_sentence
    )
    unscrambled_sentences = sentences[inv_idx]
    vector_t_s = vcat(unscrambled_sentences...)

    unscrambled_t_s = zeros(size(t_s))
    c =  1
    for i in 1:n_sentences
        data = unscrambled_sentences[i]
        for j in eachindex(data)
            unscrambled_t_s[time_intervals[c]] = data[j]
            c += 1
        end
    end
    return unscrambled_t_s
end
