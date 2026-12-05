/* Exercise public schema metadata including user comments and zero-field types. */
#include "ONElib.h"
#include <stdio.h>
#include <string.h>

int main(void)
{
    OneSchema *base = oneSchemaCreateFromText(
        "P 4 demo\nS 3 alt\nO A 1 3 INT apple\nD x 0 empty\n"
        "O B 2 4 CHAR 6 STRING bee\nG A group\nD y 1 3 DNA\n");
    if (!base || !base->nxt || base->nDefn || !base->info['.'] ||
        base->info['.']->nField || !base->info['#'] || base->info['#']->nField != 2)
        return 1;
    OneSchema *s = base->nxt;
    const int order[] = {'A','x','B','A' | 0x80,'y'};
    const char *comments[] = {"apple", "empty", "bee", "group", NULL};
    if (s->nxt || strcmp(s->primary, "demo") || s->nSecondary != 1 ||
        strcmp(s->secondary[0], "alt") || s->nDefn != 5)
        return 2;
    for (int i = 0; i < s->nDefn; i++) {
        if (s->defnOrder[i] != order[i]) return 3;
        const char *comment = s->defnComment[i];
        if (comments[i] ? (!comment || strcmp(comment, comments[i])) : comment != NULL)
            return 4;
    }
    if (!s->info['A']->isObject || !s->info['B']->contains['A'] ||
        !s->info['B']->contains['y'] || s->info['x']->nField ||
        s->info['B']->nField != 2 || s->info['B']->fieldType[0] != oneCHAR ||
        s->info['B']->fieldType[1] != oneSTRING || s->info['B']->listField != 1 ||
        s->info['y']->fieldType[0] != oneDNA)
        return 5;
    oneSchemaDestroy(base);
    puts("PASS schema definitions, user comments, fields, groups and bootstrap");
    return 0;
}
