# Summerschool 2960

This is the git with all messages and files provided for the summerschool. 

**Messages** will be simple be put in the [`Messages`](/Messages) folder as markdown files. Everytime a new message is send, we will send a mail to notify all participants.

## Getting started

You can clone this to your own pc or simply access it here via the Gitlab Web IDE.

### or fork it!

Then you can work on the files in your own repo and still get changes and new files from this one.

**Is there a way to have the fork on an another server, like keep a fork from gitlab on github?**

Yes, absolutely! This is called cross-platform forking or more commonly just mirroring. Git itself is platform-agnostic, so you can have your "fork" on GitHub even if the original is on a self-hosted GitLab.

How to do it

Since you can't click a "Fork" button across platforms, you do it manually:

1. Create an empty repo on GitHub (just click "New repository", don't initialize it)
2. Clone the GitLab repo locally:
```bash
git clone https://your-gitlab.com/owner/repo.git
cd repo
```

3. Push it to GitHub:
```bash
git remote add github https://github.com/your-username/repo.git
git push github --all    # pushes all branches
git push github --tags   # pushes all tags
```

Now you have two remotes:
```bash
git remote -v
# origin   https://your-gitlab.com/owner/repo.git  (the original)
# github   https://github.com/your-username/repo.git  (your copy)
```

#### Getting updates from the original

Same idea as before — pull from GitLab, push to GitHub:
```bash
git pull origin main          # get updates from GitLab
git push github main          # sync them to your GitHub copy
```

One thing to be aware of: This is technically a mirror/copy, not a "fork" in the platform sense — so you won't get a GitHub-style pull request button linking back to the GitLab original. If you want to contribute changes back, you'd open a merge request on GitLab manually.

Any questions, [email Peder](mailto:pbac@dtu.dk).
