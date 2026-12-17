/*
libfive: a CAD kernel for modeling with implicit functions

Copyright (C) 2018  Matt Keeter

This Source Code Form is subject to the terms of the Mozilla Public
License, v. 2.0. If a copy of the MPL was not distributed with this file,
You can obtain one at http://mozilla.org/MPL/2.0/.
*/
#pragma once

#include <type_traits>

#include <tbb/enumerable_thread_specific.h>
#include <tbb/task_group.h>

namespace libfive {

namespace detail {

  // TBB 2019 shim; delete with the oneTBB switch (nTopology/turbo#19518).
  // Captures the caller's context once at entry, so cancelling an outer
  // group is not seen if the entry runs under run_and_wait (same as before).
// TBB 2019's task_group.h defines TBB_INTERFACE_VERSION; oneTBB's may not.
#if defined(TBB_INTERFACE_VERSION) && TBB_INTERFACE_VERSION < 12000
  struct CallerCtx {
    tbb::task_group_context* ctx = tbb::task::self().group();
    bool cancelled() const { return ctx->is_group_execution_cancelled(); }
  };
#else
  // oneTBB: rely on tg.wait(); nothing extra to check.
  struct CallerCtx {
    bool cancelled() const { return false; }
  };
#endif

  template <class Divisible, class Out, class Local,
    class PreCallable, class PostCallable>
    Out multithreadRecursiveImpl(
      Divisible root, tbb::enumerable_thread_specific<Local>& locals,
      const PreCallable& pre, const PostCallable& post,
      Out* parent, unsigned childNo, const CallerCtx& callerCtx);

}   // namespace detail


  // Calls Callable on Divisible, recursing over its children.  

  // Divisible should be either a (possibly const) class or a pointer to one; in
  // either case, the class should have a method getChildren(), returning an 
  // iterable container of Divisibles with a size() method.

  // If Out is not void, PreCallable should have the signature 
  // Out(Divisible, Out* par, unsigned childNo, bool& recurse, Local&); 
  // par will be the parent of the current node, or nullptr if the current node 
  // is the root, and childNo will be which number child of that parent is
  // currently being handled (or undefined if the current node is the root).  
  // "recurse" must be set by PreCallable to instruct this algorithm whether to
  // continue recursing or to make the current node into a leaf.  While 
  // PreCallable may modify the Out that is passed in, it must do so atomically
  // if at all.
  // If Out is void, the signature should instead be
  // void(Divisible, bool& recurse, Local&).  In either case, the call must be
  // thread-safe with respect to any captured variables (i.e. only writing to 
  // atomics, if at all), and its return value is also the return value of this
  // function.

  // PostCallable should have the signature void(Divisible, Out& child, Local&)
  // if Out is not void, or void(Divisible, Local&) if it is.  PreCallable will be
  // called before recursing to children, while PostCallable will be called
  // afterward; there is no guarantee that the two will be called on the same 
  // thread (or with the same Local&).  If "recurse" is set to false by 
  // PreCallable, or if the algorithm was cancelled via tbb, PostCallable will 
  // not be called.

  // The final two function arguments (parent and childNo) should not be passed in
  // except via recursive calling.

  template <class Divisible, class Out, class Local,
    class PreCallable, class PostCallable>
    Out multithreadRecursive(
      Divisible root, tbb::enumerable_thread_specific<Local>& locals,
      const PreCallable& pre, const PostCallable& post,
      Out* parent = nullptr, unsigned childNo = -1) {
    return detail::multithreadRecursiveImpl(
      root, locals, pre, post, parent, childNo, detail::CallerCtx());
  }

namespace detail {

  template <class Divisible, class Out, class Local,
    class PreCallable, class PostCallable>
    Out multithreadRecursiveImpl(
      Divisible root, tbb::enumerable_thread_specific<Local>& locals,
      const PreCallable& pre, const PostCallable& post,
      Out* parent, unsigned childNo, const CallerCtx& callerCtx) {

    struct Task {
      Divisible root;
      tbb::enumerable_thread_specific<Local>& locals;
      const PreCallable& pre;
      const PostCallable& post;
      Out* parent;
      unsigned childNo;
      CallerCtx callerCtx;

      Task(Divisible root, tbb::enumerable_thread_specific<Local>& locals,
        const PreCallable& pre, const PostCallable& post,
        Out* parent, unsigned childNo, const CallerCtx& callerCtx)
        : root(root), locals(locals), pre(pre), post(post),
        parent(parent), childNo(childNo), callerCtx(callerCtx) {}

      void operator()() const {
        // On TBB 2019 the child's task_group may not be linked to the
        // caller's context (see CallerCtx), so stop here explicitly.  The
        // child's result is discarded, so skipping it is safe.
        if (callerCtx.cancelled()) return;
        multithreadRecursiveImpl(
          root, locals, pre, post, parent, childNo, callerCtx);
      }
    };

    bool toRecurse;
    auto getChildren = [&root]() {
      if constexpr (std::is_pointer_v<Divisible>) {
        return root->getChildren();
      }
      else {
        return root.getChildren();
      }
    };

    if constexpr (std::is_same_v<Out, void>) {
      pre(root, toRecurse, locals.local());
      if (toRecurse) {
        auto children = getChildren();
        tbb::task_group tg;
        // Run child 0 inline and leave 1..n-1 in the pool in that order, as
        // the old task_list + spawn_and_wait_for_all did: walk order decides
        // where some dual-contouring vertices land, so it keeps output stable.
        // We don't need to set parent and childNo, since when Out is void
        // they are not used.
        auto status = tbb::complete;
        if (children.size() > 0) {
          for (auto k = children.size(); k-- > 1;) {
            tg.run(Task(children[k], locals, pre, post, nullptr, -1, callerCtx));
          }
          status = tg.run_and_wait(
            Task(children[0], locals, pre, post, nullptr, -1, callerCtx));
        }
        // Skip post() if this group was cancelled, or (TBB 2019 only, see
        // CallerCtx) if the caller's context was.
        if (status != tbb::canceled && !callerCtx.cancelled()) {
          post(std::move(root), locals.local());
        }
      }
    }
    else {
      auto out = pre(root, parent, childNo, toRecurse, locals.local());
      if (toRecurse) {
        auto children = getChildren();
        tbb::task_group tg;
        // Same order as in the void branch above.
        auto status = tbb::complete;
        if (children.size() > 0) {
          for (auto k = children.size(); k-- > 1;) {
            tg.run(Task(children[k], locals, pre, post, &out,
                        static_cast<unsigned>(k), callerCtx));
          }
          status = tg.run_and_wait(
            Task(children[0], locals, pre, post, &out, 0u, callerCtx));
        }
        if (status != tbb::canceled && !callerCtx.cancelled()) {
          post(std::move(root), out, locals.local());
        }
      }
      return out;
    }
  }

}   // namespace detail

}   // namespace libfive
