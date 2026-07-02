include("fdt_trw_src.jl")

end_time = 50.0
dt = 0.01
times = (-10*dt):dt:end_time

randomness_level_shape = 2.0
randomness_level_scale = 0.1
n_input = 7
interval = 2.0

inputs = [random_input(4.0, 6.0, 0.2, 0.3, times, randomness_level_shape, randomness_level_scale) for _ in 1:n_input]
input_t_s = fill_inputs(interval, times, inputs)

input_function = cubic_spline_interpolation(times, input_t_s)

words = ["I", "like", "movies", "Snatch", "is", "my", "favourite"]
n_words = length(words)

word_placement = [0.84, 2.62, 4.8, 6.9, 8.19, 11.2, 12.7]

f = Figure(size=(6.69inch, (6.69/1.5)inch), fontsize=12pt);
ax = Axis(f[1, 1], ylabel="Intact input", xgridvisible=false, ygridvisible=false, title="Scrambling Timescale: Short")#limits=(nothing, nothing, -0.7, 3.2))
pad = 0.01
for i in 1:n_input
    i_color = colors[i]
    i_times = times[get_nth_interval_with_padding(i-1, interval, times, pad)]
    y = input_function.(i_times)
    peak_idx = argmax(y)
    lines!(i_times, y, color=i_color, linewidth=3.0)
    println(i_times[peak_idx])
    text!([word_placement[i]], [-0.4], text=words[i], align=(:center, :center),
        color=i_color, fontsize=9pt)
end
hidespines!(ax, :t, :r)
f

n_scrambles = 100

scrambled_t_s, scramble_idx = get_scrambled_input_t_s(inputs, interval, words, times)

ax = Axis(f[2, 1], xlabel="Time", ylabel="Scrambled input", xgridvisible=false, ygridvisible=false, limits=(nothing, nothing, -0.7, 3.2))
pad = 0.01
for i in 1:n_input
    i_color = colors[scramble_idx[i]]
    i_times = times[get_nth_interval_with_padding(i-1, interval, times, pad)]
    y = scrambled_t_s.(i_times)
    peak_idx = argmax(y)
    lines!(i_times, y, color=i_color, linewidth=3.0)
    text!([i_times[peak_idx]], [-0.4], text=words[scramble_idx[i]], align=(:center, :center),
        color=i_color, fontsize=9pt)
end
hidespines!(ax, :t, :r)
f
resize_to_layout!(f)

save("TRW_input_v2_FINAL.png", f, px_per_unit=10)

################################################################################
# Long timescale scrambling


n_input_long = 28
n_in_group = 7
n_groups = div(n_input_long, n_in_group)

end_time_long = interval*n_input_long
times_long = (-10*dt):dt:(end_time_long+30*dt)

inputs_long = [
    random_input(
        4.0, 6.0, 0.2, 0.3, times_long, 
        randomness_level_shape, randomness_level_scale) for _ in 1:n_input_long
]
input_t_s_long = fill_inputs(interval, times_long, inputs_long)
input_function_long = cubic_spline_interpolation(times_long, input_t_s_long)


sentence_placement = [12.5, 25.0, 40.5, 53.0] .- 5.0
sentences = ["Sentence $(i)" for i in 1:n_groups]

f = Figure(size=(6.69inch, (6.69/1.5)inch), fontsize=12pt);
ax = Axis(f[1, 1], ylabel="Intact input", xgridvisible=false, ygridvisible=false, title="Scrambling Timescale: Long" )#limits=(nothing, nothing, -0.7, 3.2))
pad = 0.01
c = 0
i_color = colors[1]
for i in 1:n_input_long
    if rem(i-1, n_in_group) == 0.0
        c += 1
        i_color = colors[c]
        text!([sentence_placement[c]], [-0.7], text=sentences[c], align=(:center, :center),
            color=colors[c], fontsize=9pt)
    end
    i_times = times_long[get_nth_interval_with_padding(i-1, interval, times_long, pad)]
    y = input_function_long.(i_times)
    peak_idx = argmax(y)
    lines!(i_times, y, color=i_color, linewidth=3.0)
end
hidespines!(ax, :t, :r)

scrambling_order = randperm(n_groups)
colors_scrambled = colors[scrambling_order]
idx = [(i*n_in_group+1):(i*n_in_group+n_in_group) for i in 0:(n_groups-1)]
idx_scrambled = idx[scrambling_order]
input_scrambled = inputs_long[stack(collect.(idx_scrambled), dims=2)[:]]
input_t_s_long_scr = fill_inputs(interval, times_long, input_scrambled)
input_function_long_scr = cubic_spline_interpolation(times_long, input_t_s_long_scr)


ax = Axis(f[2, 1], ylabel="Scrambled input", xgridvisible=false, ygridvisible=false, )#limits=(nothing, nothing, -0.7, 3.2))
c = 0
# i_color = colors_scrambled[c]
# text!([sentence_placement[scrambling_order[c]]], [-0.4], text=sentences[c], align=(:center, :center),
#       color=colors[c], fontsize=9pt)
for i in 1:n_input_long
    if rem(i-1, n_in_group) == 0.0
        c += 1
        i_color = colors_scrambled[c]
        text!([sentence_placement[c]], [-0.7], text=sentences[scrambling_order[c]], align=(:center, :center),
              color=colors[scrambling_order[c]], fontsize=9pt)
    end
    i_times = times_long[get_nth_interval_with_padding(i-1, interval, times_long, pad)]
    y = input_function_long_scr.(i_times)
    peak_idx = argmax(y)
    lines!(i_times, y, color=i_color, linewidth=3.0)

end
hidespines!(ax, :t, :r)
f

save("TRW_input_v2_long_ts_scrambling_FINAL.png", f, px_per_unit=10)

################################################################################

# Example Solution
sim_end = interval * n_input
sim_end_long = interval * n_input_long
noise_level = 0.1
p = [0.1, noise_level, scrambled_t_s]
u0 = [0.0]
tspan = (dt, sim_end)
tspan_long = (dt, sim_end_long)
save_times = dt:dt:sim_end
save_times_long = dt:dt:sim_end_long
rest_tspan = (dt, 300.0)
rest_save_times = dt:dt:300
_prob = SDEProblem(langevin, langevin_noise, u0, tspan, p)
sol = solve(_prob, saveat=save_times)
_prob_rest = SDEProblem(langevin_no_input, langevin_noise, u0, rest_tspan, p[1:2])

low_ts = 0.7
high_ts = 1.5
all_ts = [low_ts, high_ts]
low_ts_no_scramble = []
high_ts_no_scramble = []
all_no_scramble = [low_ts_no_scramble, high_ts_no_scramble]
low_ts_sols = []
high_ts_sols = []
all_sols = [low_ts_sols, high_ts_sols]
low_ts_long_scr = []
high_ts_long_scr = []
all_sols_long_scr = [low_ts_long_scr, high_ts_long_scr]
low_ts_long = []
high_ts_long = []
all_sols_long = [low_ts_long, high_ts_long]
low_ts_rest = []
high_ts_rest = []
rest_sols = [low_ts_rest, high_ts_rest]
for i in 1:n_scrambles
    scrambled_t_s, scramble_idx = get_scrambled_input_t_s(inputs, interval, words, times)
    scrambled_t_s_long, scramble_idx_long = get_scrambled_input_t_s_sentences(inputs_long, interval, n_input_long, n_in_group, times_long)
    for (i_ts, ts) in enumerate(all_ts)
        prob = remake(_prob, p=[ts, noise_level, scrambled_t_s], tspan=tspan)
        sol = solve(prob, saveat=save_times)
        sol_t_s = Array(sol)[1, :]
        unscrambled = unscramble(scramble_idx, sol_t_s, save_times, n_input)
        push!(all_sols[i_ts], unscrambled)
        
        prob = remake(_prob, p=[ts, noise_level, input_function], tspan=tspan)
        sol = solve(prob, saveat=save_times)
        sol_t_s = Array(sol)[1, :]
        push!(all_no_scramble[i_ts], sol_t_s)

        prob = remake(_prob, p = [ts, noise_level, scrambled_t_s_long], 
                        tspan=tspan_long)
        sol = solve(prob, saveat=save_times_long)
        sol_t_s = Array(sol)[1, :]
        unscrambled = unscramble_sentences(scramble_idx_long, sol_t_s, save_times_long, n_input_long, n_in_group)
        push!(all_sols_long_scr[i_ts], unscrambled)

        prob = remake(_prob, p = [ts, noise_level, input_function_long], 
                        tspan=tspan_long)
        sol = solve(prob, saveat=save_times_long)
        sol_t_s = Array(sol)[1, :]
        push!(all_sols_long[i_ts], sol_t_s)
        
        prob_rest = remake(_prob_rest, p=[ts, noise_level], tspan=rest_tspan)
        sol = solve(prob_rest, saveat=rest_save_times)
        sol_t_s = Array(sol)[1, :]
        push!(rest_sols[i_ts], sol_t_s)
    end
end

lags = 0:500
lags_sec = lags * dt
i_autocor(x) = autocor(x, lags)
low_ts_mean_acf = mean([autocor(low_ts_rest[i], lags) for i in eachindex(low_ts_rest)])
high_ts_mean_acf = mean([autocor(high_ts_rest[i], lags) for i in eachindex(high_ts_rest)])

f = Figure(size=((6.69inch*(2/3)), (6.69/1.5)inch), fontsize=12pt);

ax = Axis(f[1:2, 1], 
    limits=(nothing, nothing, -0.2, 1.05), xlabel="Lags", 
    ylabel="Autocorrelation", 
    title="Autocorrelation Function of\nSpontaneous Fluctuations",
   xgridvisible=false, ygridvisible=false)
lines!(ax, lags_sec, low_ts_mean_acf, color=colors[3], label="Short timescale process",
    linewidth=3)
lines!(ax, lags_sec, high_ts_mean_acf, color=colors[8], label="Long timescale process",
    linewidth=3)
axislegend(ax, framevisible=false)
hidespines!(ax, :r, :t)
f

save("TRW_ACF_v2_FINAL.png", f, px_per_unit=10)

ix = rand(1:n_scrambles)

f = Figure(size=((6.69*(4/3))inch, (6.69/1.5)inch), fontsize=9pt);
ax = Axis(f[1,2], ylabel="", limits=(nothing, nothing, -1.6, 1.9), title="Response to External Input\n(Short Timescale Scrambling)",
         xgridvisible=false, ygridvisible=false)

p1 = lines!(ax, collect(save_times), 
            low_ts_no_scramble[ix], color=colors[3], label="Response to intact input", linestyle=:solid, linewidth=3
)
lines!(ax, collect(save_times), 
       low_ts_sols[ix], color=:black, label="Response to scrambled input", linewidth=3, linestyle=:dash
)

axislegend(ax, framevisible=false, position=:rb)
hidespines!(ax, :r, :t)

ax = Axis(f[2, 2], xlabel="Time", ylabel="", limits=(nothing, nothing, -1.6, 3.2), xgridvisible=false, ygridvisible=false)

p2 = lines!(collect(save_times), 
            high_ts_no_scramble[ix], color=colors[8], linestyle=:solid, label="Response to intact input", linewidth=3
)
lines!(ax, collect(save_times), 
       high_ts_sols[ix], color=:black, label="Response to scrambled input", linewidth=3, linestyle=:dash
)
axislegend(ax, framevisible=false, position=:rb)
# Legend(f[1:2, 3], [p1, p2], ["Short timescale", "Long timescale"])
hidespines!(ax, :r, :t)
resize_to_layout!(f)


ax = Axis(f[1, 1], xlabel="", ylabel="Activity\n(Short Timescale Process)", limits=(nothing, nothing, -1.4, 1.8),
          title="Response to External Input\n(Long Timescale Scrambling)", xgridvisible=false, ygridvisible=false)
p3 = lines!(ax, collect(save_times_long), 
            low_ts_long[ix], color=colors[3], linestyle=:solid, label="Response to intact input", linewidth=3
)
lines!(ax, collect(save_times_long), 
       low_ts_long_scr[ix], color=:black, label="Response to scrambled input", linewidth=3, linestyle=:dash
)
# lines!(ax, collect(save_times_long), low_ts_long[1] .- low_ts_long_scr[1], color=:red, label="Difference")
axislegend(ax, framevisible=false, position=:rb)
hidespines!(ax, :r, :t)
resize_to_layout!(f)
f


ax = Axis(f[2, 1], xlabel="Time", ylabel="Activity\n(Long Timescale Process)", limits=(nothing, nothing, -1.6, 3.2),
         xgridvisible=false, ygridvisible=false)
p4 = lines!(ax, collect(save_times_long), 
            high_ts_long[ix], color=colors[8], linestyle=:solid, label="Response to intact input", linewidth=3
)
lines!(ax, collect(save_times_long), 
       high_ts_long_scr[ix], color=:black, label="Response to scrambled input", linewidth=3, linestyle=:dash
)
axislegend(ax, framevisible=false, position=:rb)
hidespines!(ax, :r, :t)
resize_to_layout!(f)
f


save("TRW_RESPONSE_v2_FINAL.png", f, px_per_unit=5)

f = Figure(size=(6.69inch, (6.69/1.5)inch), fontsize=9pt);
ax = Axis(f[1, 1], xlabel="", ylabel="Activity\n(Short Timescale Process)", title="Spontaneous Fluctuations",
         xgridvisible=false, ygridvisible=false)
lines!(ax, collect(rest_save_times), low_ts_rest[ix], color=colors[3], linewidth=3)
hidespines!(ax, :r, :t)

ax = Axis(f[2, 1], xlabel="Time", ylabel="Activity\n(Long Timescale Process)", 
         xgridvisible=false, ygridvisible=false)
lines!(ax, collect(rest_save_times), high_ts_rest[ix], color=colors[8], linewidth=3)
hidespines!(ax, :r, :t)

f
save("TRW_FDT_REST.png", f, px_per_unit=10)
