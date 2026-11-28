// Copyright (C) Mihai Preda

#pragma once

#include "clwrap.h"

#include <vector>
#include <string>
#include <future>
#include <stdexcept>

class Args;
class Context;

// A kernel that will not build. Its own type so the FFT search can tell "this
// candidate does not compile" from "this candidate computes wrong results"
// (see verifyOne in Selftest.cpp), and a std::runtime_error so that everywhere
// else it ends in the usual "FAILED: ..." -- it used to be thrown as a bare
// std::string, which no catch in the program took, so it reached
// std::terminate with no message at all.
struct KernelCompileError : std::runtime_error {
  using std::runtime_error::runtime_error;
};

class KernelCompiler {
  std::string cacheDir;
  cl_context context;
  std::string linkArgs;
  std::string baseArgs;
  std::string dump;
  const bool useCache;
  const bool verbose;
  
  std::vector<Program> clSources;
  std::vector<std::pair<std::string, std::string>> files;

  u64 contextHash{};
  
  Program compile(const string& fileName, const string& args) const;
  KernelHolder loadAux(const string& fileName, const string& kernelName, const string& args) const;

public:
  const cl_device_id deviceId;

  KernelCompiler(const Args& args, const Context* context, const string& clArgs);
  
  std::future<KernelHolder> load(const string& fileName, const string& kernelName, const string& args) const;
};
