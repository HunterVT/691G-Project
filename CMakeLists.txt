cmake_minimum_required(VERSION 4.2.3)
project(691G_Project)

set(CMAKE_CXX_STANDARD 17)

add_executable(cpg_viterbi
        main.cpp
        include/hmm.h
        include/viterbi_general.h
        include/utility.h
        include/viterbi_probability.h
        include/viterbi_log.h
        include/viterbi_scaled.h
        include/viterbi_rolling_row.h
        include/execution.h
        include/viterbi_recurrence.h
        include/viterbi_checkpoint.h
        include/construct_empirical_hmm.h
        include/segment_sequences.h
        include/segment_decoding.h
        include/run_viterbi.h
        include/export_prediction.h)
