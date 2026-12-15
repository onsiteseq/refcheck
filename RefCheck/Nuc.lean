/-
RefCheck.Nuc — нуклеотиды, комплементарность, ориентация цепи.

`N` — неопределённое основание (в FASTA и для координат вне генома).
Всё тотально: функция генома `Nat → Nuc` возвращает `N` вне диапазона,
поэтому спецификации не обрастают `Option`.
-/
set_option linter.deprecated false

namespace RefCheck

inductive Nuc | A | C | G | T | N
  deriving DecidableEq, Repr, Inhabited, BEq

namespace Nuc

def comp : Nuc → Nuc
  | A => T | T => A | C => G | G => C | N => N

@[simp] theorem comp_comp (b : Nuc) : comp (comp b) = b := by cases b <;> rfl

theorem comp_injective {a b : Nuc} (h : comp a = comp b) : a = b := by
  have := congrArg comp h; simpa using this

/-- Комплемент определённого основания всегда отличается от него самого
(нет «самокомплементарных» оснований) — защищает от путаницы `comp = id`. -/
theorem comp_ne_self (b : Nuc) (h : b ≠ N) : comp b ≠ b := by
  cases b <;> simp_all [comp]

def ofChar : Char → Nuc
  | 'A' | 'a' => A | 'C' | 'c' => C | 'G' | 'g' => G | 'T' | 't' => T
  | 'U' | 'u' => T
  | _ => N

def toChar : Nuc → Char
  | A => 'A' | C => 'C' | G => 'G' | T => 'T' | N => 'N'

/-- Индекс основания в порядке NCBI для таблиц кода: T, C, A, G. -/
def ncbiIdx : Nuc → Option Nat
  | T => some 0 | C => some 1 | A => some 2 | G => some 3 | N => none

end Nuc

def revcomp (s : List Nuc) : List Nuc := (s.map Nuc.comp).reverse

@[simp] theorem revcomp_revcomp (s : List Nuc) : revcomp (revcomp s) = s := by
  simp [revcomp, List.map_reverse, List.map_map, Function.comp_def]

@[simp] theorem length_revcomp (s : List Nuc) : (revcomp s).length = s.length := by
  simp [revcomp]

def nucsToString (s : List Nuc) : String := String.ofList (s.map Nuc.toChar)
def nucsOfString (s : String) : List Nuc := s.toList.map Nuc.ofChar

inductive Strand | plus | minus
  deriving DecidableEq, Repr, Inhabited, BEq

/-- Основание кодирующей цепи по основанию «+»-цепи генома. -/
def orient : Strand → Nuc → Nuc
  | .plus, b => b
  | .minus, b => b.comp

@[simp] theorem orient_plus (b : Nuc) : orient .plus b = b := rfl
@[simp] theorem orient_minus (b : Nuc) : orient .minus b = b.comp := rfl

end RefCheck
