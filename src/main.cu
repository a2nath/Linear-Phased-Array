// project.cpp : This file contains the 'main' function. Program execution begins and ends there.
//

#include <iostream>
#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <set>
#include "project.cuh"
#include"cuda.cuh"

#ifdef _WIN32
#include <windows.h>
#define getpid GetCurrentProcessId
#endif

using namespace std;

/* define externs */
std::mutex graphics::compute_sim_mutex;
std::mutex graphics::render_mutex;
std::condition_variable graphics::consig;
Dimensions<unsigned> graphics::render_space;


void close(Logger& logger)
{
    logger.close();
}

int main(int argc, char** argv, char** envp)
{
#ifdef _DEBUG
    std::cout << "PID: " << getpid() << std::endl;
#endif

    auto args = argparse::parse<MyArgs>(argc, argv);

    /* setup the simulation runtime parameters */
    args.init();

    cout << "arguments as follows:\n" << "-----------------------" << endl;
    args.print();

    Logger logger(args.get_json_filename(), args.output_dir);
    Simulator sim(args, logger);


    /* run the simulation and get the SNR table */
    sim.sim_run();

    /* print the permutations for the outputs */
    sim.sim_print();

    /* run the gui and the render loop until user exits */
    if (args.gui)
        sim.gui_run();

    /* print a snapshot of the gui window */
    if (args.plot)
        sim.gui_print();

    wificuda::gpu_teardown();
    close(logger);
    return 0;
}
