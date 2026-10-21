#!/bin/zsh
# Wait for the Y2 setup to finish, then verify one production checkpoint from each Mac against Lucy.
cd "${0:A:h}/.."
until grep -q "m4 chain armed" run/setup_y2.log 2>/dev/null; do sleep 60; done
./run/verify_checkpoint.sh "x 47200010675029547 m 1263220614174943 S 7415b9d8bf73ee94083f16d09c4b720ce8e8080b177c105230cce0b1b546fb3a035ee7e517b938bdd9849636aca05816911ace5aab074"
./run/verify_checkpoint.sh "x 65190000763240447 m 1729728778505855 S 5f42f172f3c904514fa94faf198b778ad976abb59d5f082da9976e53d9ae3ab2cf72c88c8361ecedb793b3e9dc7b323027fd3fb561c25c"
