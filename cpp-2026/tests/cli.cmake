# Checks of the command-line tool: exit code, standard output and standard error of lmis-eig for
# a handful of invocations. ctest runs it as
#
#     cmake -DLMIS_EIG=<path of lmis-eig> -P tests/cli.cmake
#
# Exit codes of lmis-eig: 0 success, 1 every replicate failed, 2 arguments that were refused.
cmake_minimum_required(VERSION 3.20)
if(NOT LMIS_EIG)
  message(FATAL_ERROR "usage: cmake -DLMIS_EIG=<path of lmis-eig> -P cli.cmake")
endif()
set(checks 0)
set(failed 0)

# lmis_eig(<arguments...>) runs the tool and sets `code`, `out` and `err`.
macro(lmis_eig)
  string(JOIN " " args ${ARGN})
  execute_process(COMMAND "${LMIS_EIG}" ${ARGN} RESULT_VARIABLE code OUTPUT_VARIABLE out ERROR_VARIABLE err)
endmacro()

# check(<what> <condition...>) counts one check of the last run; the condition is that of if().
macro(check what)
  math(EXPR checks "${checks} + 1")
  if(NOT (${ARGN}))
    math(EXPR failed "${failed} + 1")
    message("  FAILED: ${what}\n    lmis-eig ${args}\n    exit code ${code}, standard error: ${err}")
  endif()
endmacro()

# json(<variable> <member...>) reads a member of the JSON document in `out`. `json_error` is
# NOTFOUND if `out` is valid JSON that has the member.
macro(json variable)
  string(JSON ${variable} ERROR_VARIABLE json_error GET "${out}" ${ARGN})
endmacro()

# accepted(<arguments...>): the run succeeds, prints JSON and nothing on standard error (a
# sanitizer report would appear there).
macro(accepted)
  lmis_eig(${ARGN})
  check("exit code 0" code EQUAL 0)
  check("nothing on standard error" NOT err MATCHES ".")
  json(eig replicates 0 eig)
  check("valid JSON with an estimate" json_error STREQUAL "NOTFOUND")
endmacro()

# refused(<pattern> <arguments...>): the arguments are rejected with exit code 2 and a message
# that matches the pattern; nothing is printed on standard output.
macro(refused pattern)
  lmis_eig(${ARGN})
  check("exit code 2" code EQUAL 2)
  check("no output" NOT out MATCHES ".")
  check("message matches '${pattern}'" err MATCHES "${pattern}")
endmacro()

set(small --N 20 --M 5)

# ---- integer arguments are parsed as integers ---------------------------------------------------
# Seeds are 64-bit: two that differ only beyond the 53 bits of a double are different seeds.
accepted(${small} --seed 9007199254740992)
set(eig_a "${eig}")
accepted(${small} --seed 9007199254740993)
check("the seed is reported as given" out MATCHES "\"seed\": 9007199254740993,")
check("seeds 2^53 and 2^53 + 1 give different estimates" NOT eig STREQUAL eig_a)
accepted(${small} --seed 18446744073709551615)
check("the largest seed is reported as given" out MATCHES "\"seed\": 18446744073709551615,")
refused("--seed" ${small} --seed 18446744073709551616)
refused("--seed" ${small} --seed -1)
refused("--seed" ${small} --seed 1.5)
refused("--N" --N 1e3 --M 5)
refused("--M" --N 20 --M 5x)
refused("--reps" ${small} --reps 2.0)
refused("--threads" ${small} --threads 4294967296)
# Sample sizes whose products do not fit in the address space are refused as such.
refused("too large" --N 2 --M 9223372036854775808)
refused("too large" --N 2 --M 9223372036854775808 --method prior)

# ---- numbers that are not finite ----------------------------------------------------------------
# In the arguments they are refused, whatever the model would have made of them.
refused("--design" ${small} --model mossbauer --method prior --design nan)
refused("--design" ${small} --design inf)
refused("--noise" ${small} --noise nan)
refused("--noise" ${small} --model mossbauer --noise inf)
refused("--k" ${small} --k nan)
refused("nu" ${small} --set nu=inf)
refused("nu" ${small} --set nu=nan)
refused("nugget" ${small} --set nugget=inf)
refused("nugget" ${small} --set nugget_cond=inf)
# In the result they are a failed replicate. Here the t distributions have 0.001 degrees of
# freedom, whose draws overflow: the single inner sample has likelihood zero.
set(no_estimate --model mossbauer --N 1 --M 1 --set nu=0.001)
lmis_eig(${no_estimate})
check("exit code 1" code EQUAL 1)
json(count summary failed)
check("valid JSON" json_error STREQUAL "NOTFOUND")
check("the replicate is counted as failed" count EQUAL 1)
json(message replicates 0 error)
check("the replicate carries an error message" json_error STREQUAL "NOTFOUND")
string(JSON mean_type ERROR_VARIABLE json_error TYPE "${out}" summary mean)
check("no mean of estimates that do not exist" mean_type STREQUAL "NULL")
lmis_eig(${no_estimate} --format csv)
check("exit code 1" code EQUAL 1)
check("the summary line counts the failure" out MATCHES "failed=1\n")
check("the replicate's row ends in an error message" out MATCHES "\n0,[^\n]*,outer sample 1 of 1: [^\n]+\n")

# ---- the report describes the run ---------------------------------------------------------------
# Forward-model evaluations: N (1 + M1 + M2), without the M2 when there is no conditional
# estimate (joint target, or every parameter of interest).
foreach(run "48;--N;4;--M1;6;--M2;5" "28;--N;4;--M1;6;--M2;5;--target;joint" "28;--N;4;--M1;6;--M2;5;--dim;1"
            "28;--N;4;--M1;6;--M2;5;--dim;1;--method;prior")
  list(POP_FRONT run evaluations)
  accepted(${run})
  json(count model_evals)
  check("${evaluations} model evaluations" count EQUAL evaluations)
endforeach()
# Single importance sampling reuses nothing, so a switch that asks for reuse contradicts it.
refused("--method is" --N 10 --M 5 --method is --set prune=all)
accepted(--N 10 --M 5 --method is --options quirks)
json(count replicates 0 components)
check("--method is reuses no components" count EQUAL 0)

message("${checks} checks, ${failed} failed")
if(failed GREATER 0)
  message(FATAL_ERROR "lmis-eig: ${failed} of ${checks} checks failed")
endif()
