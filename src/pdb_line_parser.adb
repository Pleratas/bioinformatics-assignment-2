with Ada.Text_IO; use Ada.Text_IO;
with Ada.Integer_Text_IO; use Ada.Integer_Text_IO;
with Ada.Long_Float_Text_IO; use Ada.Long_Float_Text_IO;
with Ada.Characters.Handling; use Ada.Characters.Handling;

package body PDB_Line_Parser is
   
   procedure Parse_PDB_Line
     (
      Line : in String;
      X, Y, Z : out Long_Float;
      Atom_Name : out String;
      Chain_Id : out String;
      Residue_Name : out String;
      Residue_Number : out Integer;
      Insertion_Code : out String;
      Alt_Pos : out String
     ) is
   begin

      -- pragma Warnings (Off, "index for ""Line"" may assume lower bound of 1");
      pragma Assert (Line'First = 1);

      -- PDB record field positions taken from:
      -- https://www.cgl.ucsf.edu/chimera/docs/UsersGuide/tutorials/pdbintro.html
      -- (S.G. 2024-04-18):

      Atom_Name := Line (13 .. 16);
      Alt_Pos := Line (17 .. 17);
      Residue_Name := Line (18 .. 20);
      Residue_Number := Integer'Value (Line (23 .. 26));
      Insertion_Code := Line (27 .. 27);
      Chain_Id := (1 => Line (22), others => ' ');

      X := Long_Float'Value (Line (31 .. 38));
      Y := Long_Float'Value (Line (39 .. 46));
      Z := Long_Float'Value (Line (47 .. 54));
   end;

   procedure Parse_PDBx_Line
     (
      Line : in String;
      X, Y, Z : out Long_Float;
      Atom_Name : out String;
      Chain_Id : out String;
      Residue_Name : out String;
      Residue_Number : out Integer;
      Insertion_Code : out String;
      Alt_Pos : out String
     ) is

      Pos : Integer := Line'First;

      procedure Skip_Tokens
        (
         L : in String;
         Pos : in out Integer;
         N_Tokens : in Integer
        ) is
      begin
         while Pos <= L'Last and then L (Pos) = ' ' loop
            Pos := Pos + 1;
         end loop;
         for I in 1 .. N_Tokens loop
            while Pos <= L'Last and then L (Pos) /= ' ' loop
               Pos := Pos + 1;
            end loop;
            while Pos <= L'Last and then L (Pos) = ' ' loop
               Pos := Pos + 1;
            end loop;
         end loop;
      end;

      function Get_Token
        (
         L : in String;
         Pos : in out Integer;
         Len : in Integer := 0
        ) return String is

         Start_Pos : Integer := Pos;
         End_Pos : Integer;

         function Unquote (S : String) return String is
            First_Char : Character := S (S'First);
            Last_Char : Character := S (S'Last);
         begin
            if (First_Char = '"' and then Last_Char = '"') or else
              (First_Char = ''' and then Last_Char = ''')
            then
               return S (S'First + 1 .. S'Last - 1);
            else
               return S;
            end if;
         end;

      begin
         while Start_Pos <= L'Last and then L (Start_Pos) = ' ' loop
            Start_Pos := Start_Pos + 1;
         end loop;
         End_Pos := Start_Pos;
         while End_Pos <= L'Last and then L (End_Pos) /= ' ' loop
            End_Pos := End_Pos + 1;
         end loop;
         Pos := End_Pos;
         -- Put_Line (L);
         -- Put_Line (">>> " & Start_Pos'Image & End_Pos'Image);
         -- Put_Line (">>> '" & L (Start_Pos .. End_Pos - 1) & "'");
         declare
            Result : String := Unquote (L (Start_Pos .. End_Pos - 1));
            Start : Integer := Result'First;
            Finish : Integer := Result'Last;
         begin
            if Len /= 0 and then Len > Finish - Start + 1 then
               return
                 L (Start .. Finish) &
                 (1 .. Len + Start - Finish - 1 => ' ');
            else
               return L (Start .. Finish);
            end if;
         end;
      end;

      function Get_CIF_Value (S : String) return Integer is
      begin
         if S = "." or else S = "?" then
            return 0;
         else
            return Integer'Value (S);
         end if;
      end;

      function Get_CIF_Value (S : String) return Long_Float is
      begin
         if S = "." or else S = "?" then
            return 0.0;
         else
            return Long_Float'Value (S);
         end if;
      end;

   begin
      pragma Assert (Line'First = 1);
      Skip_Tokens (Line, Pos, 3);
      Atom_Name := Get_Token (Line, Pos, Atom_Name'Length);
      -- Skip_Tokens (Line, Pos, 1);
      Alt_Pos := Get_Token (Line, Pos, Alt_Pos'Length);
      Residue_Name := Get_Token (Line, Pos, Residue_Name'Length);
      Chain_Id := Get_Token (Line, Pos, Chain_Id'Length);
      Skip_Tokens (Line, Pos, 1);
      Residue_Number := Get_CIF_Value (Get_Token (Line, Pos));
      Insertion_Code := Get_Token (Line, Pos, Insertion_Code'Length);
      -- NOTE: possible optimisation -- working with chatacters:
      if Insertion_Code = "?" or else Insertion_Code = "." then
         Insertion_Code := " ";
      end if;
      X := Get_CIF_Value (Get_Token (Line, Pos));
      Y := Get_CIF_Value (Get_Token (Line, Pos));
      Z := Get_CIF_Value (Get_Token (Line, Pos));
   end;

   -- Output atom data (for debug purposes mainly):

   procedure Put
     (
      X, Y, Z : in Long_Float;
      Atom_Name : in String;
      Chain_Id : in String;
      Residue_Name : in String;
      Residue_Number : in Integer;
      Insertion_Code : in String
     ) is
   begin
      Put ("'" & Atom_Name & "'");
      Put (" ");
      Put (Chain_Id);
      Put (Residue_Name);
      Put (Residue_Number);
      Put (Insertion_Code);

      Put (X);
      Put (Y);
      Put (Z);
   end Put;

   procedure Parse_PDB_Line (Line : in String; Atom : out PDB_Atom_Type ) is
   begin
      Parse_PDB_Line (Line,
                      Atom.X, Atom.Y, Atom.Z,
                      Atom.Atom_Name,
                      Atom.Chain_Id,
                      Atom.Residue_Name,
                      Atom.Residue_Number,
                      Atom.Insertion_Code,
                      Atom.Alt_Pos
                     );
   end;

   pragma Inline (Parse_PDB_Line);

   procedure Put (Atom : in PDB_Atom_Type) is
   begin
      Put (Atom.X, Atom.Y, Atom.Z,
           Atom.Atom_Name,
           Atom.Chain_Id,
           Atom.Residue_Name,
           Atom.Residue_Number,
           Atom.Insertion_Code
          );
   end;

   pragma Inline (Put);

   function Is_CA_Atom (A : PDB_Atom_Type) return Boolean is
   begin
      return A.Atom_Name = " CA " or else A.Atom_Name = "CA  ";
   end;

   function Is_Main_Alternative (A : PDB_Atom_Type) return Boolean is
   begin
      return
        A.Alt_Pos = " " or else
        A.Alt_Pos = "." or else
        A.Alt_Pos = "A" or else
        A.Alt_Pos = "?";
   end;

   -- PDB and PDBx formats and line types:

   function PDB_Line_Format ( L : String; Format : PDB_Format_Variant )
                            return PDB_Line_Format_Kind is
   begin
      pragma Assert (L'First = 1);

      if L'Length >= 1 and then L (1) = ';' then
         return Text_Field;
      end if;

      if L'Length < 7 then
         if L'Length = 3 and then L (1 .. 3) = "END" then
            return PDB_END;
         else
            return Other;
         end if;
      end if;

      if
        (Format = PDB and then L (1 .. 6) = "ATOM  ") or else
          (Format = PDBx and then L (1 .. 5) = "ATOM ")
      then
         return ATOM;
      elsif
        (Format = PDB and then L (1 .. 6) = "HETATM") or else
        (Format = PDBx and then L (1 .. 7) = "HETATM ")
      then
         return HETATM;
      elsif L (1 .. 6) = "HEADER" then
         return HEADER;
      elsif L (1 .. 6) = "CRYST1" then
         return CRYST1;
      elsif To_Lower (L (1 .. 5)) = "data_" then
         return Data;
      else
         return Other;
      end if;

   end;

   procedure Parse_PDB_Line
     (
      Line : in String;
      Atom : out PDB_Atom_Type;
      Format_Kind : in PDB_Format_Variant
     ) is
   begin
      case Format_Kind is
         when PDB =>
            Parse_PDB_Line (Line,
                            Atom.X, Atom.Y, Atom.Z,
                            Atom.Atom_Name,
                            Atom.Chain_Id,
                            Atom.Residue_Name,
                            Atom.Residue_Number,
                            Atom.Insertion_Code,
                            Atom.Alt_Pos
                           );
         when PDBx =>
            Parse_PDBx_Line (Line,
                             Atom.X, Atom.Y, Atom.Z,
                             Atom.Atom_Name,
                             Atom.Chain_Id,
                             Atom.Residue_Name,
                             Atom.Residue_Number,
                             Atom.Insertion_Code,
                             Atom.Alt_Pos
                            );
      end case;
   end;
   
end;
