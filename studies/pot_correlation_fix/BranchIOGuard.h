#pragma once

#include <stdexcept>
#include <string>

// ROOT keeps branch addresses between calls. Clear them on entry and on every
// exit, including exceptions, before the next Python Draw/event-loop pass.
template<class Chain>
class BranchIOGuard {
public:
  explicit BranchIOGuard(Chain* chain) : chain_(chain) {
    chain_->ResetBranchAddresses();
  }
  BranchIOGuard(const BranchIOGuard&) = delete;
  BranchIOGuard& operator=(const BranchIOGuard&) = delete;
  ~BranchIOGuard() { chain_->ResetBranchAddresses(); }

  template<class T>
  void bind(const std::string& name, T* address) {
    if (!chain_->GetBranch(name.c_str())) {
      throw std::runtime_error("Missing required tuple branch: " + name);
    }
    chain_->SetBranchStatus(name.c_str(), 1);
    const int status = chain_->SetBranchAddress(name.c_str(), address);
    if (status < 0) {
      throw std::runtime_error("Cannot bind tuple branch " + name +
                               "; ROOT status=" + std::to_string(status));
    }
  }

private:
  Chain* chain_;
};
