#include "BranchIOGuard.h"
#include <cassert>
#include <map>
#include <string>

struct FakeChain {
  std::map<std::string, bool> enabled{{"weights", false}, {"cv", false}};
  std::map<std::string, void*> addresses;
  int resets = 0;
  bool mismatch = false;
  void* GetBranch(const char* name) {
    return enabled.count(name) ? this : nullptr;
  }
  void ResetBranchAddresses() { addresses.clear(); ++resets; }
  void SetBranchStatus(const char* name, int on) { enabled.at(name) = on; }
  template<class T> int SetBranchAddress(const char* name, T* address) {
    assert(enabled.at(name)); // Binding must explicitly enable the branch.
    if (mismatch) return -2;
    addresses[name] = address;
    return 0;
  }
};

int main() {
  FakeChain chain;
  int stale = 1;
  chain.addresses["cv"] = &stale;
  {
    BranchIOGuard<FakeChain> io(&chain);
    assert(chain.addresses.empty());
    int weights[1000] = {};
    double cv = 1.;
    io.bind("weights", weights);
    io.bind("cv", &cv);
    assert(chain.enabled["weights"] && chain.enabled["cv"]);
    assert(chain.addresses.size() == 2);
  }
  assert(chain.addresses.empty() && chain.resets == 2);
  bool threw = false;
  try {
    BranchIOGuard<FakeChain> io(&chain);
    int value;
    io.bind("missing", &value);
  } catch (const std::runtime_error&) { threw = true; }
  assert(threw && chain.addresses.empty() && chain.resets == 4);
  threw = false;
  chain.mismatch = true;
  try {
    BranchIOGuard<FakeChain> io(&chain);
    int value;
    io.bind("weights", &value);
  } catch (const std::runtime_error&) { threw = true; }
  assert(threw && chain.addresses.empty() && chain.resets == 6);
}
